"""Screen rainfall excess for selected design storm temporal patterns.

Input adapters use the local BoM CSV reader and PyTUFLOW ARR 2026 event
assembly. Zero excess is conditional on the selected patterns or a
pattern-independent bound and on the stated loss convention. Routing and
discharge are outside the scope of the calculation.

Examples
--------
>>> rainfall_excess_increments([(2.0, 30.0), (4.0, 30.0)], LossSpec(4.0, 2.0))
(0.0, 1.5)
"""

from __future__ import annotations

from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from enum import StrEnum
from importlib import import_module as import_module  # noqa: PLC0414 - published Ryan Tools compatibility export
from math import isclose, isfinite
from pathlib import Path
from typing import Any, Literal, Protocol, cast

from ryan_hydrology.bom_ifd import read_bom_ifd_csv as _read_bom_ifd_csv

LossTiming = Literal["fractional", "full_increment"]


class ScreeningStatus(StrEnum):
    """Classify rainfall excess or indicate insufficient screening inputs."""

    ZERO = "zero"
    POSITIVE = "positive"
    UNRESOLVED = "unresolved"


def _nonnegative(value: float, name: str) -> float:
    result = float(value)
    if not isfinite(result) or result < 0:
        msg = f"{name} must be finite and nonnegative"
        raise ValueError(msg)
    return result


@dataclass(frozen=True, slots=True)
class LossSpec:
    """Exactly one of IL/CL or IL + post-IL runoff coefficient must be specified.

    'initial_loss_mm' is the *burst* IL for a burst-only event, or the
    *storm* IL when 'DesignEvent.preburst' supplies a full preburst prefix.
    No automatic preburst subtraction or double counting occurs.
    """

    initial_loss_mm: float
    continuing_loss_mm_per_hour: float | None = None
    runoff_coefficient: float | None = None
    continuing_loss_timing: LossTiming = "fractional"

    def __post_init__(self) -> None:
        """Validate the loss magnitudes, timing and mutually exclusive options."""
        _nonnegative(self.initial_loss_mm, "initial loss")
        if self.continuing_loss_timing not in ("fractional", "full_increment"):
            msg = "Continuing-loss timing must be fractional or full_increment"
            raise ValueError(msg)
        if (self.continuing_loss_mm_per_hour is None) == (self.runoff_coefficient is None):
            msg = "Specify exactly one of continuing loss or runoff coefficient"
            raise ValueError(msg)
        if self.continuing_loss_mm_per_hour is not None:
            _nonnegative(self.continuing_loss_mm_per_hour, "continuing loss")
        if self.runoff_coefficient is not None and (
            not isfinite(self.runoff_coefficient) or not 0 <= self.runoff_coefficient <= 1
        ):
            msg = "Runoff coefficient must be finite and between zero and one"
            raise ValueError(msg)


def _loss_from_mapping(entry: object, *, loss_timing: LossTiming) -> LossSpec:
    if not isinstance(entry, dict):
        message = "Each loss entry must be an object, e.g. {'il_mm':30,'cl_mm_per_hour':5}."
        raise ValueError(message)
    values = cast("dict[str, object]", entry)
    valid = {"il_mm", "cl_mm_per_hour", "runoff_coefficient"}
    if not set(values) <= valid or "il_mm" not in values:
        message = f"Loss entries require 'il_mm' and 'cl_mm_per_hour' or 'runoff_coefficient': {values}"
        raise ValueError(message)
    cl = values.get("cl_mm_per_hour")
    coefficient = values.get("runoff_coefficient")
    return LossSpec(
        float(str(values["il_mm"])),
        continuing_loss_mm_per_hour=float(str(cl)) if cl is not None else None,
        runoff_coefficient=float(str(coefficient)) if coefficient is not None else None,
        continuing_loss_timing=loss_timing,
    )


def parse_loss_schedules(
    entries: Mapping[str, object], *, loss_timing: LossTiming = "fractional"
) -> dict[str, LossSpec | dict[int, LossSpec]]:
    """Parse loss overrides keyed by source AEP and optionally exact duration.

    Parameters
    ----------
    entries : mapping of str to object
        Nonempty source AEP labels mapped to a loss object or a dictionary
        keyed by canonical positive integer duration strings in minutes. Each
        loss object needs initial loss ('il_mm') and either continuing loss
        ('cl_mm_per_hour') or a dimensionless 'runoff_coefficient'.
    loss_timing : {'fractional', 'full_increment'}, default='fractional'
        Convention for applying continuing loss in the bin where initial loss
        is exhausted.

    Returns
    -------
    dict
        Mapping of source AEP label to fixed losses or to losses keyed by
        integer duration in minutes.

    Raises
    ------
    ValueError
        If an entry has an invalid AEP key, duration, structure or loss value.
    """
    schedules: dict[str, LossSpec | dict[int, LossSpec]] = {}
    for aep, entry in entries.items():
        if not aep.strip():
            message = "Loss AEP keys must be nonempty source labels."
            raise ValueError(message)
        if not isinstance(entry, dict):
            message = f"AEP {aep!r} must contain a loss object or duration-keyed loss objects."
            raise ValueError(message)
        data = cast("dict[str, object]", entry)
        if "il_mm" in data:
            schedules[aep] = _loss_from_mapping(data, loss_timing=loss_timing)
        else:
            durations: dict[int, LossSpec] = {}
            for key, value in data.items():
                if not key.isdecimal() or int(key) <= 0 or str(int(key)) != key:
                    message = f"Invalid duration key {key!r} for {aep!r}; use e.g. '60' in minutes."
                    raise ValueError(message)
                durations[int(key)] = _loss_from_mapping(value, loss_timing=loss_timing)
            if not durations:
                message = f"No losses specified for {aep!r}."
                raise ValueError(message)
            schedules[aep] = durations
    return schedules


@dataclass(frozen=True, slots=True)
class TemporalPattern:
    """Store source identity, timestep in minutes and rainfall percentages."""

    identity: str
    timestep_min: float
    increments_percent: tuple[float, ...]
    tp_number: int | None = None


@dataclass(frozen=True, slots=True)
class Preburst:
    """Explicit *complete-storm* prefix. Its depth is additional to burst depth.

    'per_tp_increments' matches PyTUFLOW's per-TP preburst convention. Values
    are percentages, keyed by temporal-pattern number.
    """

    depth_mm: float
    timestep_min: float
    increments_percent: tuple[float, ...]
    per_tp_increments: Mapping[int, tuple[float, ...]] | None = None


@dataclass(frozen=True, slots=True)
class DesignEvent:
    """Describe burst rainfall, optional preburst and selected patterns."""

    aep: str
    duration_min: float
    depth_mm: float
    losses: LossSpec | None
    patterns: tuple[TemporalPattern, ...] = ()
    preburst: Preburst | None = None
    source: str = "user"
    scenario: str | None = None


@dataclass(frozen=True, slots=True)
class PatternScreen:
    """Record the provenance, verdict and excess metrics of a pattern assessment."""

    aep: str
    duration_min: float
    pattern_id: str | None
    source: str
    scenario: str | None
    status: ScreeningStatus
    excess_mm: float | None
    max_excess_rate_mm_per_hour: float | None
    reason: str
    max_bin_excess_mm: float | None = None


@dataclass(frozen=True, slots=True)
class EventScreen:
    """Aggregate pattern assessments and maximum excess depths in millimetres."""

    aep: str
    duration_min: float
    source: str
    scenario: str | None
    status: ScreeningStatus
    total_patterns: int
    zero_patterns: int
    positive_patterns: int
    unresolved_patterns: int
    max_tp_total_excess_mm: float | None = None
    max_tp_bin_excess_mm: float | None = None
    max_total_pattern: str | None = None


def reduced_burst_initial_loss(storm_initial_loss_mm: float, preburst_depth_mm: float) -> float:
    """Subtract preburst depth from storm initial loss.

    Parameters
    ----------
    storm_initial_loss_mm : float
        Finite nonnegative initial loss for the complete storm in millimetres.
    preburst_depth_mm : float
        Finite nonnegative preburst rainfall depth in millimetres.

    Returns
    -------
    float
        Initial loss available at the start of the burst in millimetres.

    Raises
    ------
    ValueError
        If input is invalid or preburst exceeds storm initial loss. The latter
        requires complete-storm screening to account for possible preburst excess.
    """
    initial = _nonnegative(storm_initial_loss_mm, "storm initial loss")
    depth = _nonnegative(preburst_depth_mm, "preburst depth")
    if depth > initial:
        msg = "Preburst exceeds storm initial loss; screen a complete storm instead"
        raise ValueError(msg)
    return initial - depth


def reduce_burst_loss_schedules(
    default: LossSpec | None,
    schedules: Mapping[str, LossSpec | Mapping[int, LossSpec]],
    preburst_depth_mm: float | None,
) -> tuple[LossSpec | None, dict[str, LossSpec | dict[int, LossSpec]]]:
    """Convert storm loss schedules to a burst initial loss basis.

    Parameters
    ----------
    default : LossSpec or None
        Optional default storm loss specification.
    schedules : mapping
        Storm losses keyed by source AEP label and optionally by exact duration
        in minutes within each label.
    preburst_depth_mm : float or None
        A common nonnegative preburst depth in millimetres. None copies the
        schedules with their existing loss values.

    Returns
    -------
    LossSpec or None
        Adjusted default, or None if no default was supplied.
    dict
        Adjusted loss schedules, keyed as in the input.

    Raises
    ------
    ValueError
        If a supplied preburst depth is invalid or exceeds an affected storm
        initial loss.
    """

    def adjust(loss: LossSpec) -> LossSpec:
        if preburst_depth_mm is None:
            return loss
        return replace(loss, initial_loss_mm=reduced_burst_initial_loss(loss.initial_loss_mm, preburst_depth_mm))

    adjusted = {
        aep: {duration: adjust(loss) for duration, loss in schedule.items()}
        if isinstance(schedule, Mapping)
        else adjust(schedule)
        for aep, schedule in schedules.items()
    }
    return adjust(default) if default is not None else None, adjusted


def _fractions(increments: Sequence[float], name: str) -> tuple[float, ...]:
    if not increments:
        msg = f"{name} has no increments"
        raise ValueError(msg)
    values = tuple(_nonnegative(value, f"{name} increment") for value in increments)
    total = sum(values)
    if not 99.5 <= total <= 100.5:
        msg = f"{name} increments must sum to 100% within 0.5 percentage points"
        raise ValueError(msg)
    # ARR temporal-pattern exports can have small decimal-rounding differences.
    # Normalise to avoid screening against rainfall smaller than the design depth.
    return tuple(value / total for value in values)


def _steps(
    depth_mm: float, timestep_min: float, increments: Sequence[float], *, name: str
) -> tuple[tuple[float, float], ...]:
    depth = _nonnegative(depth_mm, f"{name} depth")
    if not isfinite(timestep_min) or timestep_min <= 0:
        msg = f"{name} timestep must be finite and positive"
        raise ValueError(msg)
    return tuple((depth * fraction, float(timestep_min)) for fraction in _fractions(increments, name))


def rainfall_excess_increments(steps: Sequence[tuple[float, float]], losses: LossSpec) -> tuple[float, ...]:
    """Apply initial and continuing loss or a runoff coefficient to rainfall bins.

    Parameters
    ----------
    steps : sequence of tuple of float
        Chronological pairs of nonnegative rainfall depth in millimetres
        and positive timestep in minutes. Both must be finite.
    losses : LossSpec
        Initial loss in millimetres followed by a dimensionless runoff
        coefficient or a continuing loss rate in millimetres per hour.

    Returns
    -------
    tuple of float
        Excess rainfall depths in millimetres in the input bin order.

    Raises
    ------
    ValueError
        If a rainfall bin has invalid depth or timestep.

    Notes
    -----
    Continuing loss in the crossing bin uses either the full increment duration
    or the fraction of rainfall remaining after initial loss. Both options are
    screening conventions without qualification against native TUFLOW accounting.
    """
    il_remaining = losses.initial_loss_mm
    increments: list[float] = []
    for rain, dt in steps:
        _nonnegative(rain, "Rainfall increment")
        if not isfinite(dt) or dt <= 0:
            msg = "Rainfall timestep must be finite and positive"
            raise ValueError(msg)
        consumed_il = min(il_remaining, rain)
        il_remaining -= consumed_il
        after_il = rain - consumed_il
        if losses.runoff_coefficient is not None:
            excess = after_il * losses.runoff_coefficient
        else:
            continuing_loss = losses.continuing_loss_mm_per_hour
            if continuing_loss is None:
                msg = "Continuing loss must be supplied for IL/CL accounting"
                raise ValueError(msg)
            post_il_fraction = after_il / rain if rain else 0.0
            continuing_fraction = 1.0 if losses.continuing_loss_timing == "full_increment" else post_il_fraction
            continuing_capacity = continuing_loss * dt / 60.0 * continuing_fraction
            excess = after_il - min(after_il, continuing_capacity)
        increments.append(excess)
    return tuple(increments)


def _rainfall_excess(steps: Sequence[tuple[float, float]], losses: LossSpec) -> tuple[float, float, float]:
    """Summarize the shared per-interval loss accounting."""
    total_excess = 0.0
    peak_rate = 0.0
    max_bin = 0.0
    for excess, (_, dt) in zip(rainfall_excess_increments(steps, losses), steps, strict=True):
        total_excess += excess
        peak_rate = max(peak_rate, excess * 60.0 / dt)
        max_bin = max(max_bin, excess)
    return total_excess, peak_rate, max_bin


def _event_excess(event: DesignEvent, pattern: TemporalPattern, losses: LossSpec) -> tuple[float, float, float]:
    """Assemble a single complete-storm hyetograph for screening."""
    burst = _steps(event.depth_mm, pattern.timestep_min, pattern.increments_percent, name="Burst")
    if not isclose(len(burst) * pattern.timestep_min, event.duration_min, rel_tol=0, abs_tol=1e-6):
        msg = "Temporal pattern timestep/increment count disagrees with design duration"
        raise ValueError(msg)
    preburst_steps: tuple[tuple[float, float], ...] = ()
    if (pb := event.preburst) is not None:
        increments = pb.increments_percent
        if pb.per_tp_increments is not None:
            if pattern.tp_number is None or pattern.tp_number not in pb.per_tp_increments:
                msg = "No matching preburst temporal pattern number"
                raise ValueError(msg)
            increments = pb.per_tp_increments[pattern.tp_number]
        preburst_steps = _steps(pb.depth_mm, pb.timestep_min, increments, name="Preburst")
    return _rainfall_excess((*preburst_steps, *burst), losses)


def screen_event(event: DesignEvent) -> tuple[PatternScreen, ...]:
    """Screen rainfall excess for the selected temporal patterns of a design event.

    Parameters
    ----------
    event : DesignEvent
        Burst duration in minutes, burst depth in millimetres, loss
        specification and selected temporal patterns. Optional explicit preburst
        rainfall is additional to the burst and requires storm initial loss.

    Returns
    -------
    tuple of PatternScreen
        Pattern results or a pattern-independent assessment if patterns are
        absent or losses are missing. Resolved results report total and maximum
        bin excess in millimetres and peak bin-mean rate in millimetres per hour.

    Raises
    ------
    ValueError
        If event duration, burst depth or preburst depth is invalid.

    Notes
    -----
    Total storm depth at or below initial loss, or a zero runoff coefficient,
    establishes zero excess without bin calculations. Otherwise missing or
    invalid patterns are unresolved. Evaluated percentages must sum to 100%
    within 0.5 percentage points and are then normalised to the design depth.
    """
    _nonnegative(event.depth_mm, "design burst depth")
    if not isfinite(event.duration_min) or event.duration_min <= 0:
        msg = "Design duration must be finite and positive"
        raise ValueError(msg)
    if event.preburst is not None:
        _nonnegative(event.preburst.depth_mm, "preburst depth")
    total_depth = event.depth_mm + (event.preburst.depth_mm if event.preburst is not None else 0)

    def make(
        status: ScreeningStatus,
        reason: str,
        pattern: str | None = None,
        excess: float | None = None,
        peak: float | None = None,
        max_bin: float | None = None,
    ) -> PatternScreen:
        return PatternScreen(
            event.aep, event.duration_min, pattern, event.source, event.scenario, status, excess, peak, reason, max_bin
        )

    if event.losses is None:
        return (make(ScreeningStatus.UNRESOLVED, "No losses supplied"),)
    losses = event.losses
    if total_depth <= losses.initial_loss_mm or losses.runoff_coefficient == 0:
        reason = (
            "Entire storm depth does not exceed initial loss"
            if total_depth <= losses.initial_loss_mm
            else "Runoff coefficient is zero"
        )
        # The bound certifies *every loaded pattern* without iterating its bins.
        # A missing TP set still yields one pattern-independent certificate;
        # reporting must not interpret that certificate as one evaluated TP.
        if event.patterns:
            return tuple(
                make(ScreeningStatus.ZERO, reason, pattern.identity, excess=0, peak=0, max_bin=0)
                for pattern in event.patterns
            )
        return (make(ScreeningStatus.ZERO, reason, excess=0, peak=0, max_bin=0),)
    if not event.patterns:
        return (make(ScreeningStatus.UNRESOLVED, "No applicable temporal patterns supplied"),)

    screened: list[PatternScreen] = []
    for pattern in event.patterns:
        try:
            excess, peak, max_bin = _event_excess(event, pattern, losses)
        except (TypeError, ValueError, OverflowError) as exc:
            screened.append(make(ScreeningStatus.UNRESOLVED, str(exc), pattern.identity))
            continue
        status = ScreeningStatus.POSITIVE if excess > 0 else ScreeningStatus.ZERO
        screened.append(
            make(
                status,
                "Positive rainfall excess" if excess > 0 else "Losses absorb every interval",
                pattern.identity,
                excess,
                peak,
                max_bin,
            )
        )
    return tuple(screened)


def summarize_events(screens: Iterable[PatternScreen]) -> tuple[EventScreen, ...]:
    """Aggregate the supplied pattern assessments by design event and scenario.

    Parameters
    ----------
    screens : iterable of PatternScreen
        Results to group by exact AEP label, duration in minutes, source and scenario.

    Returns
    -------
    tuple of EventScreen
        Groups in input encounter order with counts, maximum total and bin
        excess in millimetres and identity of the maximum-total pattern when
        available. Any unresolved row makes the group unresolved. A zero bound
        without pattern identity contributes zero to the zero-pattern count.
    """
    grouped: dict[tuple[str, float, str, str | None], list[PatternScreen]] = {}
    for screen in screens:
        grouped.setdefault((screen.aep, screen.duration_min, screen.source, screen.scenario), []).append(screen)
    results: list[EventScreen] = []
    for (aep, duration, source, scenario), group in grouped.items():
        positives = sum(item.status == ScreeningStatus.POSITIVE for item in group)
        unresolved = sum(item.status == ScreeningStatus.UNRESOLVED for item in group)
        # A pattern-independent zero bound has no TP identity and counts as
        # zero evaluated TPs, not as an invented single selected pattern.
        zeros = sum(item.status == ScreeningStatus.ZERO and item.pattern_id is not None for item in group)
        status = (
            ScreeningStatus.UNRESOLVED
            if unresolved
            else ScreeningStatus.POSITIVE
            if positives
            else ScreeningStatus.ZERO
        )
        resolved = [item for item in group if item.excess_mm is not None]
        worst = max(resolved, key=lambda item: item.excess_mm or 0) if resolved else None
        max_bin_values = [item.max_bin_excess_mm for item in resolved if item.max_bin_excess_mm is not None]
        results.append(
            EventScreen(
                aep,
                duration,
                source,
                scenario,
                status,
                len(group),
                zeros,
                positives,
                unresolved,
                worst.excess_mm if worst is not None else None,
                max(max_bin_values) if max_bin_values else None,
                worst.pattern_id if worst is not None else None,
            )
        )
    return tuple(results)


class _BoMProbability(Protocol):
    @property
    def label(self) -> str: ...


class _BoMSource(Protocol):
    @property
    def probabilities(self) -> Sequence[_BoMProbability]: ...

    @property
    def durations_min(self) -> Sequence[int]: ...

    def depth_mm_at(self, duration_min: int, probability: Any, *, convert_intensity: bool) -> object: ...


class _PatternProvider(Protocol):
    def patterns(self, duration: int, aep_name: str, output_notation: str = "aep") -> Sequence[object]: ...


class _ArrRunner(Protocol):
    def run(self) -> list[object]: ...


def _pytuflow_pattern(pattern: object) -> TemporalPattern:
    """Adapt a selected PyTUFLOW temporal pattern without re-parsing its CSV."""
    # Runtime public dataclasses in PyTUFLOW currently expose these properties.
    item = cast(Any, pattern)
    identity = f"{item.source}:{item.region or 'default'}:{item.event_id}:TP{item.tp_number:02d}"
    return TemporalPattern(
        identity, float(item.timestep), tuple(float(x) for x in item.increments), int(item.tp_number)
    )


def _pytuflow_preburst(preburst: object) -> Preburst:
    item = cast(Any, preburst)
    per = item.per_tp_increments
    return Preburst(
        float(item.depth),
        float(item.timestep),
        tuple(float(x) for x in item.increments),
        {int(k): tuple(float(x) for x in values) for k, values in per.items()} if per else None,
    )


def reconcile_arr_full_storm_override(
    event: object,
    override: LossSpec,
    *,
    complete_storm: bool,
    source_preburst_ratio: float | None,
) -> LossSpec | None:
    """Reconcile an initial loss override when PyTUFLOW omits a small preburst.

    Parameters
    ----------
    event : object
        PyTUFLOW event with optional preburst and point burst depth in millimetres.
    override : LossSpec
        Loss override supplied for the assembly mode.
    complete_storm : bool
        Whether the assembly used complete-storm mode.
    source_preburst_ratio : float or None
        Dimensionless source preburst ratio. Only a ratio in [0, 0.01) can
        reconcile an omitted preburst.

    Returns
    -------
    LossSpec or None
        Override with initial loss reduced once by the omitted depth for a
        supported conversion. Returns the original override when conversion
        is unnecessary, or None if conversion is unsupported.
    """
    if not complete_storm or getattr(event, "preburst", None) is not None:
        return override
    if source_preburst_ratio is None or not isfinite(source_preburst_ratio):
        return None
    if not 0 <= source_preburst_ratio < 0.01:
        return None
    point_raw = getattr(event, "depth_point", None)
    if not isinstance(point_raw, int | float) or not isfinite(float(point_raw)) or point_raw < 0:
        return None
    omitted_depth = float(point_raw) * source_preburst_ratio
    if not isfinite(omitted_depth) or omitted_depth > override.initial_loss_mm:
        return None
    return LossSpec(
        initial_loss_mm=max(0.0, override.initial_loss_mm - omitted_depth),
        continuing_loss_mm_per_hour=override.continuing_loss_mm_per_hour,
        runoff_coefficient=override.runoff_coefficient,
        continuing_loss_timing=override.continuing_loss_timing,
    )


def screen_arr_events(
    events: Iterable[object],
    *,
    runoff_coefficients_by_aep: Mapping[str, float] | None = None,
    losses_by_aep: Mapping[str, LossSpec | Mapping[int, LossSpec]] | None = None,
    default_losses: LossSpec | None = None,
    losses_by_event: Mapping[tuple[str, int, str | None], LossSpec] | None = None,
    continuing_loss_timing: LossTiming = "fractional",
    complete_storm: bool = False,
    source_preburst_ratios: Mapping[tuple[str, int, str | None], float | None] | None = None,
) -> tuple[PatternScreen, ...]:
    """Screen the selected events already assembled by the ARR 2026 engine.

    Parameters
    ----------
    events : iterable of object
        PyTUFLOW event results that supply areal rainfall depth in millimetres,
        duration in minutes, source AEP labels and selected temporal patterns.
    runoff_coefficients_by_aep : mapping or None
        Dimensionless coefficient by exact AEP label, used with engine initial
        loss when no loss override applies.
    losses_by_aep : mapping or None
        Loss overrides by exact AEP label, optionally by duration in minutes.
    default_losses : LossSpec or None
        Fallback override when neither an event nor AEP loss applies.
    losses_by_event : mapping or None
        Highest-priority loss override by (AEP label, duration in minutes,
        scenario).
    continuing_loss_timing : {'fractional', 'full_increment'}, default='fractional'
        Crossing-bin convention for loss specifications built from engine output.
    complete_storm : bool, default=False
        Whether overrides use complete-storm initial loss. Otherwise use
        burst initial loss.
    source_preburst_ratios : mapping or None
        Dimensionless source ratios by (AEP label, duration in minutes,
        scenario), used to reconcile preburst omissions in complete-storm mode.

    Returns
    -------
    tuple of PatternScreen
        Pattern assessments in event order, with unresolved records when the
        required override reconciliation fails.

    Notes
    -----
    PyTUFLOW selects rainfall, AEP, areal reduction, preburst and temporal
    patterns. The engine's burst-only initial loss already accounts for preburst.
    """
    screens: list[PatternScreen] = []
    for source in events:
        item = cast(Any, source)
        name = str(item.aep_name)
        coeff = runoff_coefficients_by_aep.get(name) if runoff_coefficients_by_aep is not None else None
        selection = losses_by_aep.get(name) if losses_by_aep is not None else None
        selected_losses = selection.get(int(item.duration)) if isinstance(selection, Mapping) else selection
        scenario = str(item.cc_scenario) if item.cc_scenario is not None else None
        event_key = (name, int(item.duration), scenario)
        override = (
            losses_by_event[event_key]
            if losses_by_event is not None and event_key in losses_by_event
            else selected_losses
            if selected_losses is not None
            else default_losses
        )
        if override is not None and complete_storm and item.preburst is None:
            ratio = (
                source_preburst_ratios.get((name, int(item.duration), scenario))
                if source_preburst_ratios is not None
                else None
            )
            adjusted = reconcile_arr_full_storm_override(
                item, override, complete_storm=complete_storm, source_preburst_ratio=ratio
            )
            if adjusted is None:
                screens.append(
                    PatternScreen(
                        name,
                        float(item.duration),
                        None,
                        "arr_datahub",
                        scenario,
                        ScreeningStatus.UNRESOLVED,
                        None,
                        None,
                        "Omitted preburst cannot be reconciled with full-storm IL override",
                    )
                )
                continue
            override = adjusted
        losses = (
            override
            if override is not None
            else LossSpec(
                float(item.initial_loss), runoff_coefficient=float(coeff), continuing_loss_timing=continuing_loss_timing
            )
            if coeff is not None
            else LossSpec(
                float(item.initial_loss),
                continuing_loss_mm_per_hour=float(item.continuing_loss),
                continuing_loss_timing=continuing_loss_timing,
            )
        )
        event = DesignEvent(
            name,
            float(item.duration),
            float(item.depth_areal),
            losses,
            tuple(_pytuflow_pattern(p) for p in item.patterns),
            _pytuflow_preburst(item.preburst) if item.preburst is not None else None,
            "arr_datahub",
            str(item.cc_scenario) if item.cc_scenario is not None else None,
        )
        screens.extend(screen_event(event))
    return tuple(screens)


def screen_arr_datahub(config: object, response: object) -> tuple[PatternScreen, ...]:
    """Assemble ARR 2026 input with PyTUFLOW and screen selected events.

    Parameters
    ----------
    config : pytuflow.arr.config.ArrConfig
        Engine configuration, including temporal-pattern sources.
    response : pytuflow.arr.api_client.ArrApiResponse or mapping
        Existing wrapped response or decoded ARR Data Hub JSON response.

    Returns
    -------
    tuple of PatternScreen
        Pattern assessments for engine-selected events, whose resolved rows
        report excess depths in millimetres and peak rates in millimetres per hour.

    Notes
    -----
    Local temporal-pattern increment CSVs allow engine assembly without network
    access.
    """
    from pytuflow.arr.api_client import ArrApiResponse
    from pytuflow.arr.engine import ArrEngine

    wrapped = response if isinstance(response, ArrApiResponse) else ArrApiResponse(cast(Any, response))
    engine = cast("_ArrRunner", ArrEngine(cast(Any, config), wrapped))
    return screen_arr_events(engine.run())


def _validate_arf_factor(value: float | None, *, aep: str, duration: int) -> float:
    if value is None or not isfinite(value) or not 0 <= value <= 1:
        msg = f"Missing or invalid ARF for {aep}/{duration} minutes"
        raise ValueError(msg)
    return value


def screen_bom_ifd(
    imported_ifd: _BoMSource,
    *,
    temporal_patterns: _PatternProvider | None = None,
    losses_by_aep: Mapping[str, LossSpec | Mapping[int, LossSpec]],
    default_losses: LossSpec | None = None,
    aeps: Collection[str] | None = None,
    durations_min: Collection[int] | None = None,
    arf_by_event: Mapping[tuple[str, int], float] | None = None,
    rainfall_multiplier: float = 1.0,
) -> tuple[PatternScreen, ...]:
    """Screen burst rainfall depths from an existing BoM design rainfall table.

    Parameters
    ----------
    imported_ifd : BoMIFD
        BoM intensity-frequency-duration table. Intensities are converted to
        depths in millimetres using the source duration.
    temporal_patterns : pattern provider or None
        Optional PyTUFLOW-compatible provider for applicable temporal patterns.
    losses_by_aep : mapping
        Burst losses keyed by exact source AEP label, optionally by exact duration
        in minutes within each AEP. A missing duration within a schedule is unresolved.
    default_losses : LossSpec or None
        Burst loss fallback for AEP labels absent from the mapping.
    aeps : collection of str or None
        Exact source probability labels to retain. None selects all source labels.
    durations_min : collection of int or None
        Source durations in minutes to retain. None selects all source durations.
    arf_by_event : mapping or None
        Dimensionless areal reduction factors from 0 to 1, keyed by source label
        and duration in minutes. Every selected event needs a factor if supplied.
    rainfall_multiplier : float, default=1.0
        Positive finite dimensionless multiplier on rainfall depth.

    Returns
    -------
    tuple of PatternScreen
        Pattern assessments in source probability and duration order.
        Resolved rows report excess depths in millimetres and peak bin-mean
        rate in millimetres per hour.

    Raises
    ------
    ValueError
        If the rainfall multiplier or a required areal reduction factor is invalid.

    Notes
    -----
    Percentage AEP, EY and '1 in N' labels are distinct source keys. The caller
    provides initial loss on a burst basis, accounting for preburst where applicable.
    """
    if not isfinite(rainfall_multiplier) or rainfall_multiplier <= 0:
        msg = "Rainfall multiplier must be finite and positive"
        raise ValueError(msg)
    result: list[PatternScreen] = []
    for probability in imported_ifd.probabilities:
        name = probability.label
        if aeps is not None and name not in aeps:
            continue
        schedule = losses_by_aep.get(name, default_losses)
        for duration in imported_ifd.durations_min:
            if durations_min is not None and duration not in durations_min:
                continue
            if isinstance(schedule, Mapping):
                losses = schedule.get(duration)
            else:
                losses = schedule
            arf = _validate_arf_factor(
                arf_by_event.get((name, duration)) if arf_by_event is not None else 1.0,
                aep=name,
                duration=duration,
            )
            depth_mm = float(str(imported_ifd.depth_mm_at(duration, probability, convert_intensity=True)))
            depth_mm *= arf * rainfall_multiplier
            # A reader/TP combination can lack patterns for some very short durations.
            # These events remain unresolved unless their depth is provably below IL.
            patterns: tuple[TemporalPattern, ...] = ()
            if (
                temporal_patterns is not None
                and losses is not None
                and depth_mm > losses.initial_loss_mm
                and losses.runoff_coefficient != 0
            ):
                try:
                    patterns = tuple(_pytuflow_pattern(p) for p in temporal_patterns.patterns(duration, name))
                except (LookupError, ValueError):
                    pass
                except Exception as exc:  # noqa: BLE001 - isolate external TP provider
                    # A provider may raise its own domain-specific missing-pattern
                    # exception (PyTUFLOW uses ArrError). Preserve the event as
                    # unresolved rather than incorrectly declaring it zero.
                    result.append(
                        PatternScreen(
                            name,
                            duration,
                            None,
                            "bom_ifd",
                            None,
                            ScreeningStatus.UNRESOLVED,
                            None,
                            None,
                            f"Temporal patterns unavailable: {exc}",
                        )
                    )
                    continue
            event = DesignEvent(name, duration, depth_mm, losses, patterns, source="bom_ifd")
            result.extend(screen_event(event))
    return tuple(result)


def screen_bom_ifd_csv(
    path: str | Path,
    *,
    temporal_patterns: _PatternProvider | None = None,
    losses_by_aep: Mapping[str, LossSpec | Mapping[int, LossSpec]],
    default_losses: LossSpec | None = None,
    aeps: Collection[str] | None = None,
    durations_min: Collection[int] | None = None,
    arf_by_event: Mapping[tuple[str, int], float] | None = None,
    rainfall_multiplier: float = 1.0,
) -> tuple[PatternScreen, ...]:
    """Read a BoM design rainfall CSV and screen its burst depths.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to a local BoM intensity-frequency-duration CSV.
    temporal_patterns : pattern provider or None
        Optional PyTUFLOW-compatible provider for applicable temporal patterns.
    losses_by_aep : mapping
        Burst losses keyed by exact source AEP label, optionally by exact duration
        in minutes within each AEP. A missing duration within a schedule is unresolved.
    default_losses : LossSpec or None
        Burst loss fallback for AEP labels absent from the mapping.
    aeps : collection of str or None
        Exact source probability labels to retain. None selects all source labels.
    durations_min : collection of int or None
        Source durations in minutes to retain. None selects all source durations.
    arf_by_event : mapping or None
        Dimensionless areal reduction factors from 0 to 1, keyed by source label
        and duration in minutes. Every selected event needs a factor if supplied.
    rainfall_multiplier : float, default=1.0
        Positive finite dimensionless multiplier on rainfall depth.

    Returns
    -------
    tuple of PatternScreen
        Pattern assessments in source probability and duration order.
        Resolved rows report excess depths in millimetres and peak bin-mean
        rate in millimetres per hour.

    See Also
    --------
    screen_bom_ifd : Screen a previously parsed BoM table.
    """
    reader: Callable[[Path], _BoMSource] = _read_bom_ifd_csv
    source = reader(Path(path))
    return screen_bom_ifd(
        source,
        temporal_patterns=temporal_patterns,
        losses_by_aep=losses_by_aep,
        default_losses=default_losses,
        aeps=aeps,
        durations_min=durations_min,
        arf_by_event=arf_by_event,
        rainfall_multiplier=rainfall_multiplier,
    )
