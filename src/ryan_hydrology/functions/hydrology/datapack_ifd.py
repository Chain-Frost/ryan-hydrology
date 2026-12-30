"""Read native WA BoM 2016 point-depth curves from the verified Datapack.

Use the release downloader first. All input geometries must be in GDA94 longitude,
latitude order. A spatial average of point depths has no ARF or climate adjustment.
Use h5py (optional outside Windows) with the extracted v1.4.0 complete ZIP. Example::

    path = resolve_wa_ifd(root, root / "project.json")
    curves = read_wa_curves(path, {"A": polygon}, ("01000",), (60, 1440))
    curve = curves["A", "01000"]

The original token is retained as the curve label. Review the event convention
before downstream use. Explicit zero remains zero, including offshore zeroes.
Check geographic applicability separately. No extrapolation, regridding or
partial coverage. The existing 10,000-cell window limit applies per catchment.
"""

from __future__ import annotations

import hashlib
import json
from decimal import Decimal
from importlib import import_module
from math import ceil, floor, isfinite
from typing import TYPE_CHECKING, Any

import numpy as np

from .nested_storms import DepthAnchor, GridEvidence, NativeBand, RainfallCurve
from .spatial_ifd import GDA94 as _GDA94
from .spatial_ifd import GridSpec
from .spatial_ifd_catchments import catchment_weights

if TYPE_CHECKING:
    from pathlib import Path

    from numpy.typing import NDArray
    from shapely.geometry.base import BaseGeometry

RESOURCE = "bom.ifd.wa.2016.depths"
SHA256 = "aaf1c6eed0eef19fb1117948a8900b0331e8712ba8678e22543fa1dc98fe9f6a"
RELATIVE = "profiles/complete/resources/bom-ifd-wa-2016/bom_ifd_2016_wa-coverage.nc"
STEP = Decimal("0.025")
WEST = Decimal("112.75")
NORTH = Decimal("-13.50")
ROWS = 870
COLS = 652


def _check_label(value: object, accepted: tuple[str, ...], field: str) -> None:
    """Check a source label when present. The verified schema supplies defaults."""
    if value is None:
        return
    label = value.decode("ascii") if isinstance(value, bytes) else value
    if not isinstance(label, str) or label not in accepted:
        msg = f"Invalid WA {field} declaration: {label!r}; expected {' or '.join(accepted)}"
        raise ValueError(msg)


def resolve_wa_ifd(root: Path, inventory: Path) -> Path:
    """Resolve a v1.4.0 project or legacy v1.2 inventory. The reader hashes the grid."""
    if inventory.name == "project.json":
        # The complete distribution embeds the unchanged v1.2.0 profile.
        # Only use fixed paths, never paths supplied by an untrusted config.
        index = "hydrology-datapack-1.2.0-complete.index.json"
        digest = "4a65214dd7181972a2d942f27505428d63e5b3a8e91f9fba21305aeff1bed94a"
        expected = {"schema_version": 1, "data_root": "registry", "indices": [{"path": index, "sha256": digest}]}
        if inventory != root / "project.json" or json.loads(inventory.read_bytes()) != expected:
            msg = "Wrong complete Datapack project"
            raise ValueError(msg)
        profile = root / "registry/1.2.0/complete"
        receipt = (root / index).read_bytes()
        if hashlib.sha256(receipt).hexdigest() != digest or (profile / "installed-index.json").read_bytes() != receipt:
            msg = "Wrong complete Datapack index"
            raise ValueError(msg)
        manifest = (profile / "manifest.json").read_bytes()
        if hashlib.sha256(manifest).hexdigest() != json.loads(receipt)["manifest_sha256"]:
            msg = "Wrong complete Datapack manifest"
            raise ValueError(msg)
        return profile / RELATIVE.removeprefix("profiles/complete/")

    data = json.loads(inventory.read_bytes())
    entry = data["datasets"][RESOURCE]
    if (
        data["tag"] != "v1.2.0"
        or entry["schema"] != "bom.ifd.wa.2016.netcdf-v1"
        or entry["format"] != "netcdf"
        or entry["path"] != RELATIVE
        or entry["sha256"] != SHA256
    ):
        msg = "Wrong WA IFD resource or version"
        raise ValueError(msg)
    _check_label(entry.get("units"), ("mm",), "inventory depth unit")
    _check_label(entry.get("crs"), (_GDA94,), "inventory CRS")
    return root / RELATIVE


def native_window(geometry: BaseGeometry) -> tuple[slice, slice, NDArray[np.float64]]:
    """Crop before using the existing bounded ellipsoidal weighting routine."""
    if geometry.geom_type not in ("Polygon", "MultiPolygon", "Point") or geometry.is_empty or not geometry.is_valid:
        msg = "Expected a valid, nonempty GDA94 geometry"
        raise ValueError(msg)
    x0, y0, x1, y1 = (Decimal(str(v)) for v in geometry.bounds)
    east, south = WEST + COLS * STEP, NORTH - ROWS * STEP
    point = geometry.geom_type == "Point"
    if x0 < WEST or x1 > east or y1 > NORTH or y0 < south or (point and (x1 == east or y0 == south)):
        msg = "Outside WA native grid"
        raise ValueError(msg)
    i, j = floor((NORTH - y1) / STEP), floor((x0 - WEST) / STEP)
    if point:
        end_i, end_j = i + 1, j + 1
        areas = np.ones((1, 1), dtype=np.float64)
    else:
        # Stop before cells that touch only the southern or eastern boundary.
        end_i, end_j = ceil((NORTH - y0) / STEP), ceil((x1 - WEST) / STEP)
        spec = GridSpec(NORTH - i * STEP - STEP / 2, WEST + j * STEP + STEP / 2, end_i - i, end_j - j)
        areas = catchment_weights(spec, geometry).areas_m2
    return slice(i, end_i), slice(j, end_j), areas


def unpack_weighted_depth(values: NDArray[np.uint16], areas: NDArray[np.float64], fill: int, scale: float) -> float:
    """Average contributing native cells without dropping blanks or discarding zeros."""
    if values.shape != areas.shape or np.any(areas < 0) or not np.isfinite(areas).all():
        msg = "Invalid area weights"
        raise ValueError(msg)
    valid = areas > 0
    if not valid.any() or np.any(values[valid] == fill) or not isfinite(scale) or scale <= 0:
        msg = "Missing WA depth or invalid packing"
        raise ValueError(msg)
    return float(np.average(values[valid].astype(np.float64) * scale, weights=areas[valid]))


def _check_spatial_labels(dataset: Any) -> None:
    if "crs" in dataset:
        _check_label(dataset["crs"].attrs.get("epsg_code"), (_GDA94,), "CRS")
    if "latitude" in dataset:
        _check_label(dataset["latitude"].attrs.get("units"), ("degrees_north",), "latitude unit")
    if "longitude" in dataset:
        _check_label(dataset["longitude"].attrs.get("units"), ("degrees_east",), "longitude unit")


def _bands(dataset: Any) -> dict[tuple[str, int], tuple[str, int]]:
    bands: dict[tuple[str, int], tuple[str, int]] = {}
    for divisor in (1, 10, 100, 1000):
        name = f"rainfall_depth_divisor_{divisor}"
        if name in dataset:
            attrs = dataset[name].attrs
            _check_label(attrs.get("units"), ("mm",), "depth unit")
            _check_label(attrs.get("grid_mapping"), ("crs",), "depth grid mapping")
        tokens = dataset[f"probability_token_divisor_{divisor}"][:]
        duration_axis = dataset[f"duration_minutes_divisor_{divisor}"]
        _check_label(duration_axis.attrs.get("units"), ("minutes", "min", "minute"), "duration unit")
        minutes = duration_axis[:]
        if minutes.dtype.kind not in ("i", "u") or np.any(minutes <= 0):
            msg = "WA catalogue durations must be positive integer minutes"
            raise ValueError(msg)
        for index, (token, duration) in enumerate(zip(tokens, minutes, strict=True)):
            key = (token.decode("ascii"), int(duration))
            if key in bands:
                msg = "Duplicate WA event"
                raise ValueError(msg)
            bands[key] = (name, index)
    if len(bands) != 522:
        msg = "Incomplete WA event catalogue"
        raise ValueError(msg)
    return bands


def _validate_request(sites: dict[str, BaseGeometry], tokens: tuple[str, ...], durations: tuple[int, ...]) -> None:
    if not sites or any(not name.strip() for name in sites) or not tokens or len(set(tokens)) != len(tokens):
        msg = "Provide named sites and unique probability tokens"
        raise ValueError(msg)
    if (
        not durations
        or any(type(d) is not int or d <= 0 for d in durations)
        or tuple(sorted(set(durations))) != durations
    ):
        msg = "Durations must be strictly increasing integer minutes"
        raise ValueError(msg)


def read_wa_curves(
    path: Path,
    sites: dict[str, BaseGeometry],
    tokens: tuple[str, ...],
    durations: tuple[int, ...],
    *,
    include_evidence: bool = False,
    include_shorter: bool = False,
) -> dict[tuple[str, str], RainfallCurve]:
    """Read exact native events for points or polygons. Verify the file once per batch.

    Explicit depth, duration and coordinate metadata must match the pinned
    resource schema. Tokens are original strings including leading zeroes.
    Use the source convention
    explicitly downstream. A missing contributing cell invalidates the curve.
    Set include_evidence=True to retain the native window, geometry fingerprint,
    positive cell count, weighting basis and band packing in each curve. Index
    stops are exclusive. Point weights are dimensionless. Store the exact input
    geometry separately to reproduce a polygon extraction. For nested storms,
    include_shorter also retrieves all native anchors up to the longest requested
    duration for each token. Every explicit target must still exist.
    """
    _validate_request(sites, tokens, durations)
    result: dict[tuple[str, str], RainfallCurve] = {}
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != SHA256:
            msg = "WA NetCDF checksum mismatch"
            raise ValueError(msg)
        stream.seek(0)
        with import_module("h5py").File(stream, "r") as dataset:
            _check_spatial_labels(dataset)
            bands = _bands(dataset)
            for site, geometry in sites.items():
                rows, cols, areas = native_window(geometry)
                if np.any(dataset["acquisition_status"][rows, cols][areas > 0] != 1):
                    msg = "Unacquired WA cell"
                    raise ValueError(msg)
                for token in tokens:
                    anchors: list[DepthAnchor] = []
                    packing: list[NativeBand] = []
                    selected = durations
                    if include_shorter:
                        selected = tuple(
                            sorted(
                                set(durations).union(
                                    minute for label, minute in bands if label == token and minute <= durations[-1]
                                )
                            )
                        )
                    for duration in selected:
                        if (token, duration) not in bands:
                            msg = f"Unknown native event {token!r} at {duration} minutes"
                            raise ValueError(msg)
                        name, index = bands[token, duration]
                        grid = dataset[name]
                        fill = int(grid.attrs["_FillValue"].item())
                        scale = float(grid.attrs["scale_factor"].item())
                        depth = unpack_weighted_depth(grid[index, rows, cols], areas, fill, scale)
                        if include_evidence:
                            packing.append(NativeBand(duration, name, index, fill, scale))
                        anchors.append(DepthAnchor(duration, depth))
                    evidence = None
                    if include_evidence:
                        point = geometry.geom_type == "Point"
                        evidence = GridEvidence(
                            RESOURCE,
                            SHA256,
                            geometry.geom_type,
                            hashlib.sha256(geometry.wkb).hexdigest(),
                            (rows.start, rows.stop),
                            (cols.start, cols.stop),
                            int(np.count_nonzero(areas > 0)),
                            "containing cell" if point else "ellipsoidal intersection area",
                            None if point else float(areas.sum()),
                            tuple(packing),
                        )
                    result[site, token] = RainfallCurve(
                        token,
                        f"{RESOURCE} sha256={SHA256} {site}",
                        tuple(anchors),
                        evidence=evidence,
                        cautions=("Unadjusted 1961-1990 reference. No ARF. Not historical ARR87 IFD.",),
                        provider="WA Datapack",
                        source_sha256=SHA256,
                        original_unit="mm",
                        climate_input_adjusted=False,
                        depth_basis="point" if geometry.geom_type == "Point" else "catchment_mean_point_depth",
                    )
    return result
