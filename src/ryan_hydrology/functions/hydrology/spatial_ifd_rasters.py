"""Raster interchange and reference comparisons for point-sampled spatial IFDs."""

from __future__ import annotations

import json
from collections.abc import Callable
from contextlib import closing
from dataclasses import dataclass
from decimal import Decimal
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Protocol, cast

import numpy as np
import numpy.typing as npt
import rasterio

from .spatial_ifd import ARR_ENDPOINT, SUPPORTED_GRID_CRS, WGS84, GridSpec, SpatialIFDGrid


class _Dataset(Protocol):
    width: int
    height: int
    count: int
    transform: rasterio.Affine
    crs: object | None

    def read(self, index: int) -> npt.NDArray[np.generic]: ...

    def read_masks(self, index: int) -> npt.NDArray[np.uint8]: ...

    def write(self, values: npt.NDArray[np.float64], index: int) -> None: ...

    def update_tags(self, **tags: str) -> None: ...

    def close(self) -> None: ...


@dataclass(frozen=True, slots=True)
class ReferenceGrid:
    """Hold reference depths in mm and a grid-aligned validity mask."""

    spec: GridSpec
    depths_mm: npt.NDArray[np.float64]
    valid: npt.NDArray[np.bool_]


@dataclass(frozen=True, slots=True)
class Comparison:
    """Summarize candidate-minus-reference depth errors on valid cells."""

    compared_cells: int
    reference_nodata_cells: int
    mean_bias_mm: float
    max_absolute_mm: float
    mean_absolute_mm: float
    rmse_mm: float
    max_absolute_percent: float


def _decimal_coordinate(value: float) -> Decimal:
    # Raster transforms use binary floats. Remove only sub-nanodegree noise
    # from the coordinate representation, not a whole fraction of a grid cell.
    if not isfinite(value):
        msg = "Raster transform must be finite"
        raise ValueError(msg)
    return Decimal(str(round(value, 10)))


def _reference_spec(dataset: _Dataset, *, assume_crs: str | None) -> GridSpec:
    if assume_crs is not None and assume_crs not in SUPPORTED_GRID_CRS:
        msg = "Assumed reference CRS must be GDA94 (EPSG:4283) or WGS84 (EPSG:4326)"
        raise ValueError(msg)
    crs = assume_crs if dataset.crs is None else str(dataset.crs)
    if crs is None or crs not in SUPPORTED_GRID_CRS:
        msg = "Reference must use GDA94 or WGS84; explicitly confirm the datum for a CRS-less ASCII grid"
        raise ValueError(msg)
    if assume_crs is not None and crs != assume_crs:
        msg = "Explicit reference CRS conflicts with its embedded CRS; do not relabel the raster"
        raise ValueError(msg)
    transform = dataset.transform
    if transform.b != 0 or transform.d != 0 or transform.a <= 0 or transform.e != -transform.a:
        msg = "Reference must have a north-up, unrotated, square angular grid"
        raise ValueError(msg)
    spacing = _decimal_coordinate(transform.a)
    return GridSpec(
        _decimal_coordinate(transform.f) - spacing / 2,
        _decimal_coordinate(transform.c) + spacing / 2,
        dataset.height,
        dataset.width,
        spacing,
        crs,
    )


def read_reference_raster(path: Path, *, assume_crs: str | None = None, assume_wgs84: bool = False) -> ReferenceGrid:
    """Read a single-band geographic depth raster and its validity mask.

    Parameters
    ----------
    path : pathlib.Path
        Reference raster with a north-up, unrotated grid and square cells
        in angular degrees. The caller confirms event, units (mm) and provenance.
    assume_crs : str, optional
        Confirmed datum for an input without embedded CRS. Supply GDA94
        (EPSG:4283) or WGS84 (EPSG:4326). An embedded CRS must agree with
        an explicit assumption.
    assume_wgs84 : bool, optional
        Explicitly confirm WGS84, equivalent to setting `assume_crs` to
        EPSG:4326.

    Returns
    -------
    ReferenceGrid
        Native grid geometry, float64 rainfall depths in mm and a boolean
        validity mask. The mask excludes source NoData. Transform
        coordinates are rounded to ten decimal places in degrees before
        converting from corners to centres.

    Raises
    ------
    ValueError
        Unsupported, missing or conflicting CRS, unsupported grid geometry,
        multiple bands, no valid cells or nonpositive or nonfinite valid depths.

    Notes
    -----
    The reader preserves cell registration and native datum. Reconcile
    projected and other-datum inputs separately before comparison.
    """
    if assume_wgs84:
        if assume_crs is not None and assume_crs != WGS84:
            msg = "Conflicting explicit reference CRS options"
            raise ValueError(msg)
        assume_crs = WGS84
    open_raster = cast("Callable[[Path], _Dataset]", rasterio.open)
    with closing(open_raster(path)) as dataset:
        if dataset.count != 1:
            msg = "Reference must have one band"
            raise ValueError(msg)
        spec = _reference_spec(dataset, assume_crs=assume_crs)
        depths = np.asarray(dataset.read(1), dtype=np.float64)
        valid = dataset.read_masks(1) != 0
    _validate_depths(spec, depths, valid)
    return ReferenceGrid(spec, depths, valid)


def _validate_depths(spec: GridSpec, values: npt.NDArray[np.float64], valid: npt.NDArray[np.bool_]) -> None:
    shape = (spec.rows, spec.cols)
    if values.shape != shape or valid.shape != shape or not valid.any():
        msg = "Grid dimensions must agree and at least one valid cell is required"
        raise ValueError(msg)
    selected = values[valid]
    if not np.isfinite(selected).all() or np.any(selected <= 0):
        msg = "Valid rainfall depths must be finite and positive"
        raise ValueError(msg)


def compare_reference(grid: SpatialIFDGrid, reference: ReferenceGrid) -> Comparison:
    """Compare rainfall depths on the valid reference footprint.

    Parameters
    ----------
    grid : SpatialIFDGrid
        Candidate event depths in mm, finite and positive throughout.
    reference : ReferenceGrid
        Reference depths in mm and an explicit validity mask. Valid depths
        must be positive and finite. The grid specifications must match
        exactly, including coordinates, spacing, dimensions and CRS.

    Returns
    -------
    Comparison
        Counts of compared cells and excluded reference NoData cells,
        mean signed bias (candidate minus reference), maximum and mean
        absolute error, and root-mean-square error, all in mm. Maximum
        absolute relative error is in percent of the corresponding
        reference depth.

    Raises
    ------
    ValueError
        Grids are misaligned, dimensions or masks are inconsistent,
        the reference has no valid cells, or required depths are nonpositive
        or nonfinite.

    Notes
    -----
    Confirm event identity and source baseline before interpretation.
    Statistics weight every valid cell equally. Apply independently
    justified acceptance criteria to the valid footprint only.
    """
    if grid.spec != reference.spec:
        msg = "Reference and candidate grids are not exactly aligned"
        raise ValueError(msg)
    _validate_depths(reference.spec, reference.depths_mm, reference.valid)
    _validate_depths(grid.spec, grid.depths_mm, np.ones(grid.depths_mm.shape, dtype=np.bool_))
    observed = reference.depths_mm[reference.valid]
    difference = grid.depths_mm[reference.valid] - observed
    absolute = np.abs(difference)
    return Comparison(
        int(observed.size),
        int(reference.valid.size - observed.size),
        float(np.mean(difference)),
        float(np.max(absolute)),
        float(np.mean(absolute)),
        float(np.sqrt(np.mean(np.square(difference)))),
        float(np.max(absolute / observed) * 100),
    )


def weighted_depth(grid: SpatialIFDGrid, areas_m2: npt.NDArray[np.float64]) -> float:
    """Calculate area-weighted mean rainfall depth.

    Parameters
    ----------
    grid : SpatialIFDGrid
        One event's native raster of cell-centre rainfall depths in mm.
        Cells with positive weights require finite positive depths.
    areas_m2 : numpy.ndarray
        Grid-aligned catchment and cell intersection areas in m². Values must
        be finite and nonnegative, with at least one positive area.

    Returns
    -------
    float
        Mean depth in mm, given by the sum of depth times area divided
        by the sum of contributing areas.

    Raises
    ------
    ValueError
        Invalid area or depth values, mismatched dimensions or no
        positively weighted cells.

    Notes
    -----
    Zero areas exclude cells. Compute physical intersection areas before
    calling, even when geographic cells have equal angular spacing.
    Area weighting treats each cell's point-sampled depth as
    representative of its intersected area.

    Examples
    --------
    >>> from ryan_hydrology.functions.hydrology.spatial_ifd import GDA94, IFDSource
    >>> spec = GridSpec(Decimal("-31"), Decimal("116"), 1, 2)
    >>> source = IFDSource(("AllIFDDatasets", "BoM IFD Depths"), "example", GDA94)
    >>> grid = SpatialIFDGrid(spec, source, 60, 1, np.array([[10.0, 30.0]]), 2, 0)
    >>> round(weighted_depth(grid, np.array([[1.0, 3.0]])), 6)
    25.0
    """
    if areas_m2.shape != grid.depths_mm.shape or not np.isfinite(areas_m2).all() or np.any(areas_m2 < 0):
        msg = "Areas must match the grid and be finite and nonnegative"
        raise ValueError(msg)
    valid = areas_m2 > 0
    _validate_depths(grid.spec, grid.depths_mm, valid)
    weights = areas_m2[valid]
    weights = weights / np.max(weights)
    return float(np.average(grid.depths_mm[valid], weights=weights))


def write_geotiff(
    path: Path,
    grid: SpatialIFDGrid,
    *,
    reference_depth_mm: float | None = None,
    catchment_area_m2: float | None = None,
) -> None:
    """Export an event's depths or multipliers as a geographic GeoTIFF.

    Parameters
    ----------
    path : pathlib.Path
        New destination ending in .tif or .tiff in an existing directory.
    grid : SpatialIFDGrid
        Native geographic cell geometry, event, source and finite
        positive depths in mm.
    reference_depth_mm : float, optional
        Finite positive divisor in mm to write dimensionless multipliers.
        Omit to write the original depths.
    catchment_area_m2 : float, optional
        Finite positive catchment area in m² for normalization provenance.
        Supply the corresponding catchment mean as `reference_depth_mm`.

    Raises
    ------
    ValueError
        Invalid or inconsistent normalization inputs, unresolved request
        CRS, invalid depth values or unsupported file extension.
    FileExistsError
        Destination already exists.
    OSError
        File creation or hard-link publication fails.

    Notes
    -----
    Write single-band float64 values with tags for the source, cache
    snapshot, native and request CRS, event, units and normalization. Stage
    the complete file beside the destination and publish through an
    exclusive hard link. The filesystem must support hard links.
    """
    if catchment_area_m2 is not None and (
        reference_depth_mm is None or not isfinite(catchment_area_m2) or catchment_area_m2 <= 0
    ):
        msg = "Catchment normalization requires a positive area and reference depth"
        raise ValueError(msg)
    spec = grid.spec
    request_crs = grid.source.effective_request_crs(spec)
    values = grid.depths_mm if reference_depth_mm is None else grid.multipliers(reference_depth_mm)
    _validate_depths(spec, values, np.ones(values.shape, dtype=np.bool_))
    if path.suffix.lower() not in {".tif", ".tiff"}:
        msg = "GeoTIFF output must have a .tif or .tiff extension"
        raise ValueError(msg)
    if path.exists() or path.is_symlink():
        raise FileExistsError(path)
    transform = rasterio.Affine(
        float(spec.spacing),
        0.0,
        float(spec.xllcorner),
        0.0,
        -float(spec.spacing),
        float(spec.north_lat + spec.spacing / 2),
    )
    with TemporaryDirectory(dir=path.parent) as directory:
        staged = Path(directory) / "grid.tif"
        dataset = cast(
            "_Dataset",
            rasterio.open(
                staged,
                "w",
                driver="GTiff",
                width=spec.cols,
                height=spec.rows,
                count=1,
                dtype="float64",
                crs=spec.crs,
                transform=transform,
                compress="deflate",
            ),
        )
        with closing(dataset):
            dataset.write(values, 1)
            dataset.update_tags(
                IFD_DATASET_PATH=json.dumps(grid.source.table_path),
                IFD_CACHE_SNAPSHOT=grid.source.snapshot,
                IFD_SOURCE_ENDPOINT=ARR_ENDPOINT,
                IFD_GRID_CRS=spec.crs,
                IFD_REQUEST_CRS=request_crs,
                IFD_REQUEST_MAPPING="native centres" if request_crs == spec.crs else "PROJ coordinate transform",
                IFD_SOURCE_STATUS="point-sampled; BoM raster equivalence not established",
                IFD_DURATION_MIN=str(grid.duration_min),
                IFD_AEP_PERCENT=str(grid.aep_percent),
                IFD_UNITS="mm" if reference_depth_mm is None else "dimensionless",
                IFD_REFERENCE_DEPTH_MM="" if reference_depth_mm is None else str(reference_depth_mm),
                IFD_CATCHMENT_AREA_M2="" if catchment_area_m2 is None else str(catchment_area_m2),
                IFD_ATTRIBUTION="ARR Data Hub; BoM 2016 IFD material: Commonwealth of Australia 2016, CC BY 4.0",
            )
        path.hardlink_to(staged)
