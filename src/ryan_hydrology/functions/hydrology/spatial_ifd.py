"""Build resumable point-sampled intensity-frequency-duration grids."""

from __future__ import annotations

import hashlib
import json
import sqlite3
import time
from collections.abc import Callable, Iterator, Sequence
from contextlib import closing
from dataclasses import dataclass
from datetime import UTC, datetime
from decimal import Decimal
from email.utils import parsedate_to_datetime
from math import isfinite
from pathlib import Path
from typing import cast
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
import numpy.typing as npt

ARR_ENDPOINT = "https://data.arr-software.org/"
GDA94 = "EPSG:4283"
WGS84 = "EPSG:4326"
SUPPORTED_GRID_CRS = (GDA94, WGS84)
MAX_GRID_CELLS = 10_000
_MAX_RESPONSE_BYTES = 8 * 1024 * 1024


@dataclass(frozen=True, slots=True)
class Point:
    """Exact decimal-degree coordinate; its CRS is defined by the calling context."""

    latitude: Decimal
    longitude: Decimal

    def __post_init__(self) -> None:
        """Require finite coordinates within geographic bounds."""
        if not self.latitude.is_finite() or not self.longitude.is_finite():
            msg = "Coordinates must be finite"
            raise ValueError(msg)
        if not -90 <= self.latitude <= 90 or not -180 <= self.longitude <= 180:
            msg = "Coordinates are outside geographic bounds"
            raise ValueError(msg)

    def params(self) -> dict[str, str]:
        """Return ARR Data Hub JSON query fields for all IFD datasets."""
        return {
            "lat_coord": format(self.latitude.normalize(), "f"),
            "lon_coord": format(self.longitude.normalize(), "f"),
            "type": "json",
            "AllIFDDatasets": "1",
        }


@dataclass(frozen=True, slots=True)
class GridSpec:
    """North-west cell centre and angular spacing in an explicit geographic CRS."""

    north_lat: Decimal
    west_lon: Decimal
    rows: int
    cols: int
    spacing: Decimal = Decimal("0.025")
    crs: str = GDA94

    def __post_init__(self) -> None:
        """Check the grid reference system and spatial extent."""
        if self.crs not in SUPPORTED_GRID_CRS:
            msg = "Grid CRS must be GDA94 (EPSG:4283) or WGS84 (EPSG:4326)"
            raise ValueError(msg)
        if self.rows <= 0 or self.cols <= 0 or self.rows * self.cols > MAX_GRID_CELLS:
            msg = f"Grid must contain 1-{MAX_GRID_CELLS} cells"
            raise ValueError(msg)
        if not self.spacing.is_finite() or self.spacing <= 0:
            msg = "Grid spacing must be finite and positive"
            raise ValueError(msg)
        Point(self.north_lat, self.west_lon)
        half = self.spacing / 2
        Point(self.north_lat + half, self.west_lon - half)
        Point(
            self.north_lat - (self.rows - 1) * self.spacing - half,
            self.west_lon + (self.cols - 1) * self.spacing + half,
        )

    def points(self) -> Iterator[tuple[int, int, Point]]:
        """Yield cells in north-to-south, west-to-east raster order."""
        for row in range(self.rows):
            for col in range(self.cols):
                yield row, col, Point(self.north_lat - row * self.spacing, self.west_lon + col * self.spacing)

    @property
    def xllcorner(self) -> Decimal:
        """Return the western edge longitude in decimal degrees."""
        return self.west_lon - self.spacing / 2

    @property
    def yllcorner(self) -> Decimal:
        """Return the southern edge latitude in decimal degrees."""
        return self.north_lat - (self.rows - 1) * self.spacing - self.spacing / 2


@dataclass(frozen=True, slots=True)
class IFDSource:
    """Exact table path under JSON layers and operator-defined cache snapshot.

    The snapshot is a local namespace, NOT a claim about the server's data version.
    Use a new namespace for an intentional refresh; never replace old responses.
    request_crs is the operator-selected scalar API coordinate convention, not
    an assertion about the CRS of the server's underlying raster.
    """

    table_path: tuple[str, ...]
    snapshot: str
    request_crs: str | None = None

    def __post_init__(self) -> None:
        """Check the source table, snapshot and optional ARR reference system."""
        if self.request_crs is not None and self.request_crs not in SUPPORTED_GRID_CRS:
            msg = "ARR request CRS must be GDA94 (EPSG:4283) or WGS84 (EPSG:4326)"
            raise ValueError(msg)
        if len(self.table_path) < 2 or any(not key.strip() for key in self.table_path):
            msg = "Specify the exact layer and IFD table path"
            raise ValueError(msg)
        if self.table_path[0] == "RecIFD":
            msg = "Recommended IFDs are not a substitute for an explicitly selected source dataset"
            raise ValueError(msg)
        if not self.snapshot.strip():
            msg = "A nonempty cache snapshot is required"
            raise ValueError(msg)

    def effective_request_crs(self, spec: GridSpec) -> str:
        """Resolve the selected API coordinate convention.

        The scalar ARR API does not declare a datum. WGS84-only workflows
        retain the previous convention; GDA94 grids require an explicit
        operator decision before cache lookup or fetch.
        """
        if self.request_crs is not None:
            return self.request_crs
        if spec.crs == WGS84:
            return WGS84
        msg = "GDA94 sampling requires an explicit ARR request CRS; confirm the service coordinate convention"
        raise ValueError(msg)


def _request_points(spec: GridSpec, source: IFDSource) -> Iterator[tuple[int, int, Point]]:
    """Transform grid centres only, not the raster, to the selected request datum."""
    request_crs = source.effective_request_crs(spec)
    if request_crs == spec.crs:
        yield from spec.points()
        return

    from pyproj import Transformer

    transformer = Transformer.from_crs(spec.crs, request_crs, always_xy=True, allow_ballpark=False)
    for row, col, point in spec.points():
        longitude, latitude = cast(
            "tuple[float, float]",
            transformer.transform(float(point.longitude), float(point.latitude), errcheck=True),
        )
        yield row, col, Point(Decimal(str(latitude)), Decimal(str(longitude)))


@dataclass(frozen=True, slots=True)
class IFDTable:
    """Store point rainfall depths in mm by duration (minutes) and AEP (%)."""

    durations_min: tuple[int, ...]
    aeps_percent: tuple[float, ...]
    depths_mm: tuple[tuple[float, ...], ...]

    def depth(self, duration_min: int, aep_percent: float) -> float:
        """Exact tabulated event only; no interpolation or extrapolation."""
        try:
            row = self.durations_min.index(duration_min)
            col = self.aeps_percent.index(aep_percent)
        except ValueError as exc:
            msg = f"Requested duration {duration_min} min / AEP {aep_percent}% is not tabulated"
            raise ValueError(msg) from exc
        return self.depths_mm[row][col]


def _mapping(value: object) -> dict[str, object]:
    if not isinstance(value, dict):
        msg = "Expected a JSON object"
        raise ValueError(msg)
    mapping = cast("dict[object, object]", value)
    if not all(isinstance(key, str) for key in mapping):
        msg = "JSON object keys must be strings"
        raise ValueError(msg)
    return cast("dict[str, object]", mapping)


def _array(value: object) -> list[object]:
    if not isinstance(value, list):
        msg = "Expected a JSON array"
        raise ValueError(msg)
    return cast("list[object]", value)


def _number(value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        msg = "Expected a numeric JSON value"
        raise ValueError(msg)
    result = float(value)
    if not isfinite(result):
        msg = "Nonfinite IFD value"
        raise ValueError(msg)
    return result


def _duration(value: object) -> int:
    number = _number(value)
    if not number.is_integer() or number <= 0:
        msg = "Duration must be positive whole minutes"
        raise ValueError(msg)
    return int(number)


def _aep(value: object) -> float:
    number = _number(value)
    if not 0 < number <= 100:
        msg = "AEP must be in percent, in (0, 100]"
        raise ValueError(msg)
    return number


def _positive_depth(value: object) -> float:
    number = _number(value)
    if number <= 0:
        msg = "IFD depth must be positive (missing or NoData depths are not accepted)"
        raise ValueError(msg)
    return number


def parse_ifd(raw: bytes, point: Point, source: IFDSource) -> IFDTable:
    """Read an explicitly selected split-format rainfall depth table.

    Parameters
    ----------
    raw : bytes
        Original ARR Data Hub JSON response.
    point : Point
        Expected decimal-degree latitude and longitude in the request
        coordinate convention. Both must match the echoed coordinates.
    source : IFDSource
        Exact case-sensitive table path under `layers`.

    Returns
    -------
    IFDTable
        Positive finite depths in mm, with rows indexed by positive whole
        minutes and columns indexed by annual exceedance probability in
        (0, 100] percent. Source order is retained along both axes.

    Raises
    ------
    ValueError
        Invalid JSON or encoding, mismatched coordinates, missing exact
        keys, nonnumeric or out-of-range values, empty or duplicate axes,
        or inconsistent dimensions.

    Notes
    -----
    Confirm dataset identity and units externally. The response table
    carries neither unit nor baseline metadata. The parser checks the
    coordinate echo and structure and preserves the tabulated depths.

    References
    ----------
    ARR Data Hub 2026v1, `AllIFDDatasets / BoM IFD Depths`. See the
    retained point sample and baseline evidence at
    https://github.com/Chain-Frost/ryan-tools/blob/main/docs/work/2026-11-28-spatial-ifd-grids.md.

    Examples
    --------
    >>> point = Point(Decimal("-31"), Decimal("116"))
    >>> source = IFDSource(("AllIFDDatasets", "BoM IFD Depths"), "example", GDA94)
    >>> raw = (
    ...     b'{"input_data":{"Latitude":-31,"Longitude":116},'
    ...     b'"layers":{"AllIFDDatasets":{"BoM IFD Depths":'
    ...     b'{"index":[60],"columns":[1],"data":[[50]]}}}}'
    ... )
    >>> parse_ifd(raw, point, source).depth(60, 1)
    50.0
    """
    root = _mapping(cast("object", json.loads(raw)))
    inputs = _mapping(root.get("input_data"))
    if (
        Decimal(str(_number(inputs.get("Latitude")))) != point.latitude
        or Decimal(str(_number(inputs.get("Longitude")))) != point.longitude
    ):
        msg = "ARR response coordinates do not match the requested point"
        raise ValueError(msg)
    value: object = root.get("layers")
    for key in source.table_path:
        mapping = _mapping(value)
        if key not in mapping:
            msg = f"Missing exact IFD source key {key!r}; available keys: {sorted(mapping)}"
            raise ValueError(msg)
        value = mapping[key]
    table = _mapping(value)
    durations = tuple(_duration(item) for item in _array(table.get("index")))
    aeps = tuple(_aep(item) for item in _array(table.get("columns")))
    depths = tuple(tuple(_positive_depth(item) for item in _array(row)) for row in _array(table.get("data")))
    if not durations or not aeps or len(set(durations)) != len(durations) or len(set(aeps)) != len(aeps):
        msg = "IFD axes must be nonempty and unique"
        raise ValueError(msg)
    if len(depths) != len(durations) or any(len(row) != len(aeps) for row in depths):
        msg = "IFD table dimensions do not match its axes"
        raise ValueError(msg)
    return IFDTable(durations, aeps, depths)


def _cache_key(point: Point, source: IFDSource) -> str:
    return json.dumps(
        {"schema": 1, "endpoint": ARR_ENDPOINT, "params": point.params(), "snapshot": source.snapshot},
        sort_keys=True,
        separators=(",", ":"),
    )


class PointCache:
    """Immutable raw point responses, committed separately for restart safety.

    Use a local filesystem database. One downloader process per cache is the
    supported usage; SQLite transactions also protect the stored rows.
    """

    def __init__(self, path: Path) -> None:
        self.path = path
        path.parent.mkdir(parents=True, exist_ok=True)
        with closing(sqlite3.connect(path)) as connection, connection:
            connection.execute(
                """CREATE TABLE IF NOT EXISTS spatial_ifd_points_v1 (
                    request_key TEXT PRIMARY KEY,
                    retrieved_utc TEXT NOT NULL,
                    sha256 TEXT NOT NULL,
                    response BLOB NOT NULL
                )"""
            )

    def get(self, point: Point, source: IFDSource) -> bytes | None:
        """Return checksum-verified raw bytes or None for a missing key.

        The key uses the request coordinates and snapshot. The dataset
        path selects a table when the payload is parsed.
        """
        with closing(sqlite3.connect(self.path)) as connection:
            row = cast(
                "tuple[bytes, str] | None",
                connection.execute(
                    "SELECT response, sha256 FROM spatial_ifd_points_v1 WHERE request_key = ?",
                    (_cache_key(point, source),),
                ).fetchone(),
            )
        if row is None:
            return None
        raw, digest = row
        if hashlib.sha256(raw).hexdigest() != digest:
            msg = "Cached IFD response checksum mismatch; inspect the cache or use a new snapshot"
            raise ValueError(msg)
        return raw

    def store(self, point: Point, source: IFDSource, raw: bytes) -> IFDTable:
        """Admit only a validated response; retain the first committed payload."""
        parse_ifd(raw, point, source)
        with closing(sqlite3.connect(self.path)) as connection, connection:
            connection.execute(
                "INSERT OR IGNORE INTO spatial_ifd_points_v1 VALUES (?, ?, ?, ?)",
                (_cache_key(point, source), datetime.now(UTC).isoformat(), hashlib.sha256(raw).hexdigest(), raw),
            )
        saved = self.get(point, source)
        if saved is None:
            msg = "Committed IFD response could not be read"
            raise RuntimeError(msg)
        return parse_ifd(saved, point, source)


def _retry_delay(header: str | None, attempt: int) -> float:
    if not header:
        return float(2**attempt)
    try:
        seconds = float(header)
    except ValueError:
        try:
            date = parsedate_to_datetime(header)
            seconds = (date - datetime.now(UTC)).total_seconds()
        except (TypeError, ValueError, OverflowError):
            seconds = 0.0
    if not isfinite(seconds) or seconds > 60:
        msg = "Server requested a long retry delay; stop and resume the download later"
        raise RuntimeError(msg)
    return max(float(2**attempt), seconds)


def fetch_arr_point(point: Point) -> bytes:
    """Fetch one documented point request, serially and with bounded retries.

    Parameters
    ----------
    point : Point
        Decimal-degree latitude and longitude in the caller-confirmed
        request coordinate convention.

    Returns
    -------
    bytes
        Original response body, up to 8 MiB. Validate it with `parse_ifd`.

    Raises
    ------
    urllib.error.URLError
        Request fails or the HTTP status is ineligible for another attempt.
    TimeoutError
        A request timeout propagates on the last attempt.
    ValueError
        Response exceeds the byte limit.
    RuntimeError
        Server retry delay exceeds 60 seconds or is nonfinite.

    Notes
    -----
    Use the ARR Data Hub all-datasets point query. Allow up to four attempts
    with a 60-second request timeout and a one-second pause before each
    attempt. Only HTTP 429, HTTP 5xx and transport failures are eligible
    for retries. Confirm the proposed batch volume with the service.

    References
    ----------
    ARR Data Hub point API, https://data.arr-software.org/.
    """
    url = f"{ARR_ENDPOINT}?{urlencode(point.params())}"
    for attempt in range(4):
        time.sleep(1.0)
        try:
            # Fixed HTTPS service and URL-encoded numeric coordinates.
            with urlopen(url, timeout=60) as response:  # noqa: S310
                raw = response.read(_MAX_RESPONSE_BYTES + 1)
            if len(raw) > _MAX_RESPONSE_BYTES:
                msg = "ARR response exceeds the configured size limit"
                raise ValueError(msg)
            return raw
        except HTTPError as exc:
            try:
                if attempt == 3 or not (exc.code == 429 or 500 <= exc.code < 600):
                    raise
                delay = _retry_delay(exc.headers.get("Retry-After"), attempt)
            finally:
                exc.close()
            time.sleep(delay)
        except (URLError, TimeoutError):
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    msg = "Unreachable ARR retry state"
    raise RuntimeError(msg)


@dataclass(frozen=True, slots=True)
class SpatialIFDGrid:
    """Store one exact event's cell-centre depths and source information.

    The depth array holds mm in north-to-south, west-to-east raster order.
    Duration is in minutes and annual exceedance probability is in percent.
    The cache and fetch counts refer to cells filled during collection.
    """

    spec: GridSpec
    source: IFDSource
    duration_min: int
    aep_percent: float
    depths_mm: npt.NDArray[np.float64]
    cached_cells: int
    fetched_cells: int

    def multipliers(self, reference_depth_mm: float) -> npt.NDArray[np.float64]:
        """Divide by an explicitly supplied positive point or catchment mean depth."""
        return self.depths_mm / _positive_depth(reference_depth_mm)


@dataclass(frozen=True, slots=True)
class IFDEvent:
    """An exact source-table event, with duration in minutes and AEP in percent."""

    duration_min: int
    aep_percent: float

    def __post_init__(self) -> None:
        """Validate duration in minutes and AEP in percent."""
        _duration(self.duration_min)
        _aep(self.aep_percent)


@dataclass(frozen=True, slots=True)
class CacheCoverage:
    """Validated coverage for the selected source and events, without network access."""

    cached_cells: int
    missing_points: tuple[Point, ...]


def _event_depths(table: IFDTable, events: Sequence[IFDEvent]) -> tuple[float, ...]:
    return tuple(table.depth(event.duration_min, event.aep_percent) for event in events)


def _validate_events(events: Sequence[IFDEvent]) -> None:
    if not events or len(set(events)) != len(events):
        msg = "Events must be nonempty and unique"
        raise ValueError(msg)


def inspect_cache(spec: GridSpec, source: IFDSource, cache: PointCache, events: Sequence[IFDEvent]) -> CacheCoverage:
    """Measure validated cache coverage for the selected events offline.

    Parameters
    ----------
    spec : GridSpec
        Native grid geometry and CRS. Centres are mapped to the request
        coordinate convention before lookup.
    source : IFDSource
        Dataset table path, cache snapshot and request coordinate convention.
    cache : PointCache
        Local response cache keyed by request coordinates and snapshot.
    events : sequence of IFDEvent
        Nonempty, unique exact events with duration in minutes and AEP
        in percent.

    Returns
    -------
    CacheCoverage
        Validated cell count and missing request points in north-to-south,
        west-to-east grid order. Coordinates are in request decimal degrees.

    Raises
    ------
    ValueError
        Invalid event selection, unresolved request CRS, corrupt cache,
        missing source table or unavailable event in a stored response.
    """
    _validate_events(events)
    missing: list[Point] = []
    for _, _, point in _request_points(spec, source):
        raw = cache.get(point, source)
        if raw is None:
            missing.append(point)
        else:
            _event_depths(parse_ifd(raw, point, source), events)
    return CacheCoverage(spec.rows * spec.cols - len(missing), tuple(missing))


def collect_grids(
    spec: GridSpec,
    source: IFDSource,
    cache: PointCache,
    events: Sequence[IFDEvent],
    *,
    max_new_points: int = 0,
    fetcher: Callable[[Point], bytes] = fetch_arr_point,
) -> tuple[SpatialIFDGrid, ...]:
    """Collect all selected events, parsing each cached point just once.

    Parameters
    ----------
    spec : GridSpec
        Native geographic cell centres and dimensions, up to 10,000 cells.
    source : IFDSource
        Dataset table path, cache snapshot and request coordinate convention.
    cache : PointCache
        Local cache to read and append validated point responses.
    events : sequence of IFDEvent
        Nonempty, unique exact duration (minutes) and AEP (percent) pairs.
    max_new_points : int, optional
        Allowed missing-cell count from 0 to 10,000. Zero requires full
        offline coverage.
    fetcher : callable, optional
        Function accepting a request `Point` and returning its raw JSON bytes.
        Defaults to the ARR point API.

    Returns
    -------
    tuple of SpatialIFDGrid
        One native-CRS grid per event in input order. Each grid contains
        cell-centre depths in mm and the source, cache and fetch counts.

    Raises
    ------
    ValueError
        Invalid event selection or source, invalid stored or fetched
        payloads, exceeded point budget, or more than ten million
        event-cell values.

    Notes
    -----
    Complete cached-cell validation and the budget check before the first
    fetch. Every new payload must contain all requested events and is
    committed before the next fetch. Fetch, coordinate transformation and
    cache I/O errors propagate. Failure leaves validated cached responses
    available for restart. Grid values describe point samples at cell
    centres. Verify equivalence independently before treating them as an
    authoritative gridded source.
    """
    events = tuple(events)
    _validate_events(events)
    if not 0 <= max_new_points <= MAX_GRID_CELLS:
        msg = "New-point budget is outside the supported range"
        raise ValueError(msg)
    if len(events) * spec.rows * spec.cols > 10_000_000:
        msg = "Batch exceeds ten million event-cell values; split event selection"
        raise ValueError(msg)

    depths = np.empty((len(events), spec.rows, spec.cols), dtype=np.float64)
    missing: list[tuple[int, int, Point]] = []
    for row, col, point in _request_points(spec, source):
        raw = cache.get(point, source)
        if raw is None:
            missing.append((row, col, point))
        else:
            depths[:, row, col] = _event_depths(parse_ifd(raw, point, source), events)
    if len(missing) > max_new_points:
        msg = f"{len(missing)} missing points exceed the explicit new-point budget ({max_new_points})"
        raise ValueError(msg)

    for row, col, point in missing:
        raw = fetcher(point)
        _event_depths(parse_ifd(raw, point, source), events)
        table = cache.store(point, source, raw)
        depths[:, row, col] = _event_depths(table, events)

    fetched = len(missing)
    cached = spec.rows * spec.cols - fetched
    return tuple(
        SpatialIFDGrid(spec, source, event.duration_min, event.aep_percent, depths[index], cached, fetched)
        for index, event in enumerate(events)
    )


def collect_grid(
    spec: GridSpec,
    source: IFDSource,
    cache: PointCache,
    duration_min: int,
    aep_percent: float,
    *,
    max_new_points: int = 0,
    fetcher: Callable[[Point], bytes] = fetch_arr_point,
) -> SpatialIFDGrid:
    """Collect a single exact event using `collect_grids`.

    Parameters
    ----------
    spec : GridSpec
        Native geographic cell centres and dimensions, up to 10,000 cells.
    source : IFDSource
        Dataset table path, cache snapshot and request coordinate convention.
    cache : PointCache
        Local cache to read and append validated point responses.
    duration_min : int
        Positive tabulated whole duration in minutes.
    aep_percent : float
        Tabulated annual exceedance probability in (0, 100] percent.
    max_new_points : int, optional
        Allowed missing-cell count from 0 to 10,000. Zero requires full
        offline coverage.
    fetcher : callable, optional
        Function accepting a request `Point` and returning raw JSON bytes.
        Defaults to the ARR point API.

    Returns
    -------
    SpatialIFDGrid
        Native-CRS cell-centre depths in mm with event identity, source and
        cache and fetch counts from `collect_grids`.

    Raises
    ------
    ValueError
        Invalid duration or AEP, or source, payload or budget validation
        fails in `collect_grids`.
    """
    return collect_grids(
        spec,
        source,
        cache,
        (IFDEvent(duration_min, aep_percent),),
        max_new_points=max_new_points,
        fetcher=fetcher,
    )[0]


def write_ascii_grid(path: Path, spec: GridSpec, values: npt.NDArray[np.float64]) -> None:
    """Write an ESRI ASCII grid in native geographic degrees.

    Parameters
    ----------
    path : pathlib.Path
        Destination file. The parent directory must exist and the file
        must be new.
    spec : GridSpec
        Grid dimensions, native geographic CRS, and cell geometry in
        decimal degrees.
    values : numpy.ndarray
        Finite positive depths in mm or dimensionless multipliers, shaped
        as (rows, cols), with the north-west value first.

    Raises
    ------
    ValueError
        Values have mismatched dimensions or are nonfinite or nonpositive.
    FileExistsError
        Destination already exists.
    OSError
        Destination cannot be created or written.

    Notes
    -----
    The format encodes the south-west outer corner and spacing in degrees.
    Assign `spec.crs` on import because ASCII has no embedded CRS. Retain
    the source and units separately. The header declares -9999 as NoData,
    and all written cells have a positive value.
    """
    if values.shape != (spec.rows, spec.cols) or not np.isfinite(values).all() or np.any(values <= 0):
        msg = "Grid must have the stated dimensions and finite positive values"
        raise ValueError(msg)
    header = (
        f"ncols {spec.cols}\nnrows {spec.rows}\nxllcorner {spec.xllcorner:f}\n"
        f"yllcorner {spec.yllcorner:f}\ncellsize {spec.spacing:f}\nNODATA_value -9999\n"
    )
    # Format all values before creating the destination. No silent overwrite.
    lines = [" ".join(format(float(value), ".17g") for value in row) for row in values]
    with path.open("x", encoding="ascii", newline="\n") as stream:
        stream.write(header + "\n".join(lines) + "\n")
