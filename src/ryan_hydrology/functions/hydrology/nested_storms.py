"""Construct experimental nested-frequency storms from rainfall-depth curves.

Rainfall depths are in millimetres. Durations and timesteps are integer
minutes. Source downloads, model execution and IFD extrapolation are outside
this module.

Examples
--------
>>> curve = RainfallCurve("1%", "synthetic", (DepthAnchor(5, 4.0), DepthAnchor(10, 6.0)))
>>> generate_storm(curve, 10, timestep_min=5, loading="BL").gross_mm
(2.0, 4.0)
"""

from __future__ import annotations

import csv
from bisect import bisect_left
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from itertools import accumulate, pairwise
from math import fsum, isclose, isfinite
from pathlib import Path
from typing import Any, Literal, Protocol

from ryan_core.functions.file_publication import staged_new_output

from ._nested_storm_evidence import BomFileEvidence as _BomFileEvidence
from .rainfall_inputs.qualification import Location as _Location
from .rainfall_loss_screening import LossSpec, rainfall_excess_increments, reduced_burst_initial_loss

Loading = Literal["FL", "ML", "BL"]
LossMode = Literal["burst", "storm_reduce", "complete"]
WORKBOOK_DURATIONS_MIN = (60, 180, 360, 720, 1440, 4320)


def _nonnegative(value: float, name: str) -> float:
    if not isfinite(value) or value < 0:
        msg = f"{name} must be finite and nonnegative"
        raise ValueError(msg)
    return value


def _minutes(value: int, name: str) -> int:
    if type(value) is not int or value <= 0:
        msg = f"{name} must be positive integer minutes"
        raise ValueError(msg)
    return value


def _arf(value: float) -> float:
    if not isfinite(value) or not 0 <= value <= 1:
        msg = "ARF must be finite and within [0, 1]"
        raise ValueError(msg)
    return value


@dataclass(frozen=True, slots=True)
class DepthAnchor:
    """Point IFD depth and separate applied factors for this duration.

    For already climate-adjusted upstream point depths use rainfall_factor=1.
    ARF defaults to point rainfall; never supply an already areal depth here.
    """

    duration_min: int
    point_depth_mm: float
    arf: float = 1.0
    rainfall_factor: float = 1.0

    def __post_init__(self) -> None:
        """Validate the source data and adjustment factors."""
        _minutes(self.duration_min, "Anchor duration")
        _nonnegative(self.point_depth_mm, "Point depth")
        _arf(self.arf)
        if not isfinite(self.rainfall_factor) or self.rainfall_factor <= 0:
            msg = "Rainfall factor must be finite and positive"
            raise ValueError(msg)
        _nonnegative(self.scenario_point_mm, "Scenario point depth")

    @property
    def scenario_point_mm(self) -> float:
        """Return the scenario point rainfall in millimetres."""
        return self.point_depth_mm * self.rainfall_factor

    def adjusted_mm(self, arf_override: float | None = None) -> float:
        """Return scenario rainfall in millimetres after areal reduction."""
        return self.scenario_point_mm * (self.arf if arf_override is None else _arf(arf_override))


@dataclass(frozen=True, slots=True)
class NativeBand:
    """NetCDF variable, zero-based band, packing and original duration."""

    duration_min: int
    variable: str
    index: int
    fill: int
    scale: float


@dataclass(frozen=True, slots=True)
class GridEvidence:
    """GDA94 native extraction with zero-based, stop-exclusive index ranges."""

    resource: str
    sha256: str
    geometry_type: str
    geometry_wkb_sha256: str
    rows: tuple[int, int]
    columns: tuple[int, int]
    contributing_cells: int
    weighting: str
    contributing_area_m2: float | None
    bands: tuple[NativeBand, ...]
    crs: str = "EPSG:4283"


@dataclass(frozen=True, slots=True)
class ArrFileEvidence:
    """Identity and unverified input echo from one saved ARR Data Hub response."""

    sha256: str
    datahub_version: str | None
    latitude: str | None
    longitude: str | None
    available_layers: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class RainfallCurve:
    """One site, exact source probability label, and climate scenario.

    Optional metadata addresses the point-depth inputs. The input climate
    state is independent of the per-anchor rainfall factors used during
    generation. A source digest covers saved file bytes or the canonical
    response validated by the ARR cache, depending on the source.
    """

    aep: str
    source: str
    anchors: tuple[DepthAnchor, ...]
    scenario: str | None = None
    cautions: tuple[str, ...] = ()
    ifd_baseline_year: int | None = None
    area_km2: float | None = None
    source_arf_override: float | None = None
    evidence: GridEvidence | ArrFileEvidence | _BomFileEvidence | None = None
    provider: str | None = None
    source_sha256: str | None = None
    source_version: str | None = None
    retrieved_utc: str | None = None
    location: _Location | None = None
    original_unit: str | None = None
    climate_input_adjusted: bool | None = None
    depth_basis: Literal["point", "catchment_mean_point_depth"] = "point"
    region_labels: tuple[tuple[str, str], ...] = ()

    def __post_init__(self) -> None:
        """Validate the source data and adjustment factors."""
        if not self.aep.strip() or not self.source.strip() or not self.anchors:
            msg = "Rainfall curve requires AEP, source and anchors"
            raise ValueError(msg)
        durations = tuple(anchor.duration_min for anchor in self.anchors)
        if durations != tuple(sorted(set(durations))):
            msg = "Rainfall anchors must be strictly increasing and unique"
            raise ValueError(msg)
        if self.area_km2 is not None:
            _nonnegative(self.area_km2, "Catchment area")
        if self.source_arf_override is not None:
            _arf(self.source_arf_override)
            if any(anchor.arf != self.source_arf_override for anchor in self.anchors):
                msg = "Source ARF override disagrees with stored anchor factors"
                raise ValueError(msg)


@dataclass(frozen=True, slots=True)
class EventLosses:
    """Loss selection for one target event; factors apply BEFORE PB reduction.

    Preburst depth/prefix is already scenario-specific. Alternatively, a ratio
    multiplies the scenario point depth at the full target burst duration.
    The explicit prefix uses the same timestep as the nested burst.
    Proportional loss (fraction, not percent) precedes IL/CL and applies to
    both the prefix and burst, or to the omitted PB used for IL reduction.
    """

    spec: LossSpec
    mode: LossMode = "burst"
    initial_loss_factor: float = 1.0
    continuing_loss_factor: float = 1.0
    preburst_depth_mm: float | None = None
    preburst_ratio: float | None = None
    preburst_increments_mm: tuple[float, ...] = ()
    proportional_loss_fraction: float = 0.0
    source: str = "user"
    preburst_source: str | None = None
    climate_factors_source: str | None = None

    def __post_init__(self) -> None:
        """Validate the source data and adjustment factors."""
        _nonnegative(self.initial_loss_factor, "IL factor")
        _nonnegative(self.continuing_loss_factor, "CL factor")
        if not isfinite(self.proportional_loss_fraction) or not 0 <= self.proportional_loss_fraction <= 1:
            msg = "Proportional loss fraction must be within [0, 1]"
            raise ValueError(msg)
        if self.spec.runoff_coefficient is not None and self.proportional_loss_fraction != 0:
            msg = "Do not combine proportional loss with the post-IL runoff coefficient"
            raise ValueError(msg)
        if self.spec.runoff_coefficient is not None and self.continuing_loss_factor != 1:
            msg = "A CL factor is not applicable to runoff coefficient losses"
            raise ValueError(msg)
        for value in self.preburst_increments_mm:
            _nonnegative(value, "Preburst increment")
        supplied = sum((self.preburst_depth_mm is not None, self.preburst_ratio is not None))
        if self.preburst_depth_mm is not None:
            _nonnegative(self.preburst_depth_mm, "Preburst depth")
        if self.preburst_ratio is not None:
            _nonnegative(self.preburst_ratio, "Preburst ratio")
        valid = (
            (self.mode == "burst" and supplied == 0 and not self.preburst_increments_mm)
            or (self.mode == "storm_reduce" and supplied == 1 and not self.preburst_increments_mm)
            or (self.mode == "complete" and supplied == 0 and bool(self.preburst_increments_mm))
        )
        if not valid:
            msg = "Choose exactly one preburst convention: burst, storm_reduce or complete"
            raise ValueError(msg)

    def applied(self, scenario_point_mm: float) -> tuple[LossSpec, float]:
        """Return adopted loss parameters and preburst depth (included or omitted)."""
        initial = self.spec.initial_loss_mm * self.initial_loss_factor
        preburst = fsum(self.preburst_increments_mm)
        if self.mode == "storm_reduce":
            if self.preburst_ratio is not None:
                preburst = self.preburst_ratio * scenario_point_mm
            elif self.preburst_depth_mm is not None:
                preburst = self.preburst_depth_mm
            initial = reduced_burst_initial_loss(initial, preburst * (1 - self.proportional_loss_fraction))
        continuing = self.spec.continuing_loss_mm_per_hour
        return (
            LossSpec(
                initial,
                continuing_loss_mm_per_hour=(
                    continuing * self.continuing_loss_factor if continuing is not None else None
                ),
                runoff_coefficient=self.spec.runoff_coefficient,
                continuing_loss_timing=self.spec.continuing_loss_timing,
            ),
            preburst,
        )


@dataclass(frozen=True, slots=True)
class DepthCheck:
    """Record the target and maximum rolling depths in millimetres."""

    duration_min: int
    target_mm: float
    maximum_rolling_mm: float


@dataclass(frozen=True, slots=True)
class StormResult:
    """Record the generated rainfall series, source factors and depth checks."""

    curve: RainfallCurve
    duration_min: int
    timestep_min: int
    loading: Loading
    arf_override: float | None
    gross_mm: tuple[float, ...]
    excess_mm: tuple[float, ...] | None
    loss_selection: EventLosses | None
    applied_losses: LossSpec | None
    preburst_mm: float
    preburst_intervals: int
    depth_checks: tuple[DepthCheck, ...]

    @property
    def burst_total_mm(self) -> float:
        """Return gross burst depth in millimetres, excluding preburst."""
        return fsum(self.gross_mm[self.preburst_intervals :])


def _interval_order(duration_min: int, timestep_min: int, loading: Loading) -> tuple[int, ...]:
    count = duration_min // timestep_min
    if loading == "FL":
        return tuple(range(count))
    if loading == "BL":
        return tuple(range(count - 1, -1, -1))
    if loading != "ML":
        msg = "Loading must be FL, ML or BL"
        raise ValueError(msg)
    last_odd = count - 1 if count % 2 == 0 else count - 2
    order = (*range(last_odd, 0, -2), *range(0, count, 2))
    # These three workbook sheets place the centre one interval earlier.
    if timestep_min == 1 and duration_min in (360, 1440, 4320):
        return (*order[1:], order[0])
    return order


def _interpolate_increments(
    times: tuple[int, ...], depths: tuple[float, ...], duration_min: int, timestep_min: int
) -> tuple[float, ...]:
    edges = [0.0]
    for minute in range(timestep_min, duration_min + 1, timestep_min):
        index = bisect_left(times, minute)
        if minute == times[index]:
            edges.append(depths[index])
        else:
            fraction = (minute - times[index - 1]) / (times[index] - times[index - 1])
            edges.append(depths[index - 1] + fraction * (depths[index] - depths[index - 1]))
    increments = tuple(right - left for left, right in pairwise(edges))
    if any(value < 0 for value in increments):
        msg = "Interpolation produced negative rainfall"
        raise ArithmeticError(msg)
    return increments


def _burst(
    curve: RainfallCurve, duration_min: int, timestep_min: int, loading: Loading, arf_override: float | None
) -> tuple[tuple[float, ...], tuple[DepthCheck, ...], DepthAnchor]:
    _minutes(duration_min, "Storm duration")
    _minutes(timestep_min, "Timestep")
    if duration_min % timestep_min:
        msg = "Storm duration must be an integer multiple of timestep"
        raise ValueError(msg)
    if arf_override is not None:
        _arf(arf_override)
    anchors = tuple(anchor for anchor in curve.anchors if anchor.duration_min <= duration_min)
    if not anchors or anchors[-1].duration_min != duration_min or anchors[0].duration_min > timestep_min:
        msg = "Require an exact target-duration anchor and source coverage at or below the timestep"
        raise ValueError(msg)
    times = (0, *(anchor.duration_min for anchor in anchors))
    depths = (0.0, *(anchor.adjusted_mm(arf_override) for anchor in anchors))
    if any(right < left for left, right in pairwise(depths)):
        msg = "Adjusted cumulative depths decrease; check ARF/CC factors and input IFD"
        raise ValueError(msg)
    increments = _interpolate_increments(times, depths, duration_min, timestep_min)
    burst = tuple(increments[index] for index in _interval_order(duration_min, timestep_min, loading))
    if not isclose(fsum(burst), depths[-1], rel_tol=1e-12, abs_tol=1e-10):
        msg = "Nested storm mass balance failed"
        raise ArithmeticError(msg)
    prefix = tuple(accumulate(burst, initial=0.0))
    checks: list[DepthCheck] = []
    for anchor, depth in zip(anchors, depths[1:], strict=True):
        if anchor.duration_min % timestep_min == 0:
            width = anchor.duration_min // timestep_min
            maximum = max(prefix[end] - prefix[end - width] for end in range(width, len(prefix)))
            checks.append(DepthCheck(anchor.duration_min, depth, maximum))
    return burst, tuple(checks), anchors[-1]


def generate_storm(
    curve: RainfallCurve,
    duration_min: int,
    *,
    timestep_min: int = 1,
    loading: Loading = "ML",
    arf_override: float | None = None,
    losses: EventLosses | None = None,
) -> StormResult:
    """Generate a nested burst, optionally with preburst and rainfall excess.

    Parameters
    ----------
    curve : RainfallCurve
        Source IFD anchors with point depths in millimetres and separate
        rainfall and areal reduction factors.
    duration_min : int
        Target burst duration in minutes, matching an exact source anchor.
    timestep_min : int, default=1
        Positive interval in minutes. It must divide the target duration and
        be at least the shortest duration in the source curve.
    loading : {'FL', 'ML', 'BL'}, default='ML'
        Place incremental depths in front-, middle- or back-loaded order.
    arf_override : float or None
        Replacement dimensionless areal reduction factor in [0, 1] for all
        durations, or None to use the source factors.
    losses : EventLosses or None
        Optional loss mode and coefficients with explicit preburst assumptions.

    Returns
    -------
    StormResult
        Gross and optional excess rainfall in millimetres per interval.
        Includes source and factor provenance, preburst information, and maximum
        rolling depths for source durations divisible by the timestep.

    Raises
    ------
    ValueError
        If timing, curve coverage, factor or loading is invalid, adjusted
        cumulative depths decrease, or the loss calculation has invalid inputs.
    ArithmeticError
        If interpolation produces a negative increment or burst mass balance fails.

    Notes
    -----
    The method linearly interpolates adjusted cumulative depth on duration
    and reorders the resulting duration-derived increments according to the
    selected loading. Rolling-depth checks quantify differences from the
    input anchors.
    """
    burst, checks, target = _burst(curve, duration_min, timestep_min, loading, arf_override)
    if losses is None:
        return StormResult(
            curve, duration_min, timestep_min, loading, arf_override, burst, None, None, None, 0.0, 0, checks
        )
    applied, preburst = losses.applied(target.scenario_point_mm)
    gross = (*losses.preburst_increments_mm, *burst)
    retained = 1 - losses.proportional_loss_fraction
    excess = rainfall_excess_increments(tuple((depth * retained, float(timestep_min)) for depth in gross), applied)
    return StormResult(
        curve,
        duration_min,
        timestep_min,
        loading,
        arf_override,
        gross,
        excess,
        losses,
        applied,
        preburst,
        len(losses.preburst_increments_mm),
        checks,
    )


class BomProbability(Protocol):
    """Identify a probability in the source BoM table."""

    @property
    def label(self) -> str:
        """Return the exact source probability label."""
        ...


class BomDepthSource(Protocol):
    """Represent the BoM depth interface used by the rainfall adapter."""

    @property
    def probabilities(self) -> Sequence[BomProbability]:
        """Return the probabilities available in the source table."""
        ...

    @property
    def durations_min(self) -> Sequence[int]:
        """Return the durations available in the source table in minutes."""
        ...

    def depth_mm_at(self, duration_min: int, probability: Any, *, convert_intensity: bool) -> object:
        """Return source rainfall depth in millimetres."""
        ...


def curve_from_bom(
    ifd: BomDepthSource,
    aep: str,
    *,
    source: str,
    arf_by_duration: Mapping[int, float] | None = None,
    rainfall_factors: Mapping[int, float] | None = None,
    scenario: str | None = None,
) -> RainfallCurve:
    """Adapt a parsed BoM IFD table to a rainfall depth curve.

    Parameters
    ----------
    ifd : BomDepthSource
        BoM intensity-frequency-duration table supporting conversion of source
        intensities to depth in millimetres.
    aep : str
        Exact probability label in the source table.
    source : str
        Identifier for the BoM source.
    arf_by_duration : mapping or None
        Dimensionless areal reduction factors keyed by duration in minutes.
        A supplied mapping must cover every source duration. None uses unity.
    rainfall_factors : mapping or None
        Positive dimensionless rainfall multipliers keyed by duration in
        minutes. A supplied mapping must cover every source duration. None uses unity.
    scenario : str or None
        Scenario label associated with the supplied factors, if applicable.

    Returns
    -------
    RainfallCurve
        BoM point depths ordered by source duration with provenance and
        adjustment factors attached.

    Raises
    ------
    ValueError
        If the source probability does not match uniquely or an anchor is invalid.
    KeyError
        If a supplied factor mapping omits a source duration.
    """
    probabilities = tuple(item for item in ifd.probabilities if item.label == aep)
    if len(probabilities) != 1:
        msg = f"Expected exactly one BoM probability matching {aep!r}"
        raise ValueError(msg)
    anchors = tuple(
        DepthAnchor(
            duration,
            float(str(ifd.depth_mm_at(duration, probabilities[0], convert_intensity=True))),
            1.0 if arf_by_duration is None else arf_by_duration[duration],
            1.0 if rainfall_factors is None else rainfall_factors[duration],
        )
        for duration in sorted(ifd.durations_min)
    )
    return RainfallCurve(aep, source, anchors, scenario, provider="BoM", climate_input_adjusted=False)


class ArrEvent(Protocol):
    """Structural subset of PyTUFLOW's public EventResult."""

    @property
    def aep_name(self) -> str:
        """Return the exact event probability label."""
        ...

    @property
    def duration(self) -> float:
        """Return the burst duration in minutes."""
        ...

    @property
    def depth_point(self) -> float:
        """Return point rainfall depth in millimetres."""
        ...

    @property
    def depth_areal(self) -> float:
        """Return areal rainfall depth in millimetres."""
        ...

    @property
    def arf(self) -> float:
        """Return the dimensionless areal reduction factor."""
        ...

    @property
    def cc_scenario(self) -> str | None:
        """Return the upstream climate scenario label when available."""
        ...

    @property
    def initial_loss(self) -> float:
        """Return the initial loss in millimetres."""
        ...

    @property
    def continuing_loss(self) -> float:
        """Return the continuing loss in millimetres per hour."""
        ...

    @property
    def preburst(self) -> object | None:
        """Return the upstream preburst data if present."""
        ...


def curves_from_arr(events: Iterable[ArrEvent], *, source: str) -> tuple[RainfallCurve, ...]:
    """Build rainfall curves for one site from assembled PyTUFLOW ARR events.

    Parameters
    ----------
    events : iterable of ArrEvent
        Events from one site with durations in integer minutes, point and
        areal depths in millimetres, and dimensionless ARFs. Supply all
        necessary source anchors, including durations without ensemble patterns.
    source : str
        Identifier for the source of the event records.

    Returns
    -------
    tuple of RainfallCurve
        A curve per exact source AEP label and scenario in encounter order,
        with anchors sorted by duration. Upstream scenario factors are already
        included in the point depths.

    Raises
    ------
    ValueError
        If no events are provided, anchor inputs are invalid or point depth
        and ARF disagree with the reported areal depth.
    """
    groups: dict[tuple[str, str | None], list[DepthAnchor]] = {}
    for event in events:
        if not isfinite(event.duration) or event.duration != int(event.duration):
            msg = "ARR anchor duration must be integer minutes"
            raise ValueError(msg)
        anchor = DepthAnchor(int(event.duration), event.depth_point, event.arf)
        if not isclose(anchor.adjusted_mm(), event.depth_areal, rel_tol=1e-9, abs_tol=1e-8):
            msg = "ARR point depth, ARF and areal depth disagree"
            raise ValueError(msg)
        groups.setdefault((event.aep_name, event.cc_scenario), []).append(anchor)
    if not groups:
        msg = "No ARR events supplied"
        raise ValueError(msg)
    return tuple(
        RainfallCurve(
            aep,
            source,
            tuple(sorted(anchors, key=lambda anchor: anchor.duration_min)),
            scenario,
            provider="ARR Data Hub",
            original_unit="mm",
            climate_input_adjusted=True if scenario is not None else None,
        )
        for (aep, scenario), anchors in groups.items()
    )


def burst_losses_from_arr(event: ArrEvent) -> EventLosses:
    """Reuse the initial and continuing losses of an assembled ARR burst event.

    Parameters
    ----------
    event : ArrEvent
        PyTUFLOW burst event with initial loss in millimetres and continuing
        loss in millimetres per hour. The upstream losses already incorporate
        its climate and preburst adjustments.

    Returns
    -------
    EventLosses
        Burst loss selection with upstream scenario provenance.

    Raises
    ------
    ValueError
        If the event has explicit preburst or its loss values are invalid.
        A complete storm requires a chosen preburst prefix at the nested timestep.
    """
    if event.preburst is not None:
        msg = "ARR event has explicit preburst; supply complete-storm EventLosses with a chosen prefix"
        raise ValueError(msg)
    return EventLosses(
        LossSpec(event.initial_loss, continuing_loss_mm_per_hour=event.continuing_loss),
        source="PyTUFLOW assembled burst event",
        climate_factors_source=f"PyTUFLOW assembled {event.cc_scenario}" if event.cc_scenario is not None else None,
    )


def write_tuflow_csv(path: Path, storms: Mapping[str, StormResult], *, kind: Literal["gross", "excess"]) -> None:
    """Write candidate rainfall increments to a new workbook-shaped CSV.

    Parameters
    ----------
    path : pathlib.Path
        Destination path. The output is created exclusively.
    storms : mapping of str to StormResult
        Named storms on one common timestep. Column names must be nonblank
        and unique after trimming and case folding. Time is reserved.
    kind : {'gross', 'excess'}
        Which rainfall increment series to export.

    Raises
    ------
    ValueError
        If storm names, timestep, kind or rainfall series are invalid.
    FileExistsError
        If the destination already exists.

    Notes
    -----
    Time is in hours and rainfall is in millimetres per interval. Leading and
    trailing zero values bracket each storm. Shorter storms have blank cells
    after their trailing zero. This output has no native TUFLOW qualification.
    """
    names = {name.strip().casefold() for name in storms}
    if not storms or "" in names or "time" in names:
        msg = "Nonempty storm names required; Time is reserved"
        raise ValueError(msg)
    if len(names) != len(storms):
        msg = "Storm CSV columns must be unique after trimming whitespace and ignoring case"
        raise ValueError(msg)
    if kind not in ("gross", "excess"):
        msg = "Select gross or excess rainfall explicitly"
        raise ValueError(msg)
    steps = {storm.timestep_min for storm in storms.values()}
    if len(steps) != 1:
        msg = "TUFLOW CSV requires a common timestep"
        raise ValueError(msg)
    timestep = next(iter(steps))
    columns: list[tuple[float, ...]] = []
    for storm in storms.values():
        values = storm.gross_mm if kind == "gross" else storm.excess_mm
        if not values or any(not isfinite(value) or value < 0 for value in values):
            msg = "Missing or invalid selected rainfall series"
            raise ValueError(msg)
        columns.append((0.0, *values, 0.0))
    with staged_new_output(path) as staged, staged.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["Time", *storms])
        for index in range(max(map(len, columns))):
            writer.writerow([index * timestep / 60, *(col[index] if index < len(col) else "" for col in columns)])
