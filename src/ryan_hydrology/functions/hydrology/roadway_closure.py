"""Closure policy on supplied hydraulic state: hours, m³/s, m and m/s.

No universal trafficability threshold or hydraulic solver is provided.
"""

from dataclasses import dataclass, field
from math import isfinite
from typing import Literal

from .closure_intervals import (
    ClosureResult,
    IntervalMethod,
    calculate_closure_intervals,
    calculate_state_intervals,
    validate_time_axis,
)

HydraulicField = Literal["discharge", "depth", "velocity"]
Criterion = Literal["discharge", "depth", "velocity", "depth_velocity"]


@dataclass(frozen=True)
class EventIdentity:
    """Source and event labels; do not infer frequency units from labels."""

    source: str
    location: str
    scenario: str = ""
    aep: str = ""
    duration: str = ""
    tp: str = ""
    source_directory: str = ""


@dataclass(frozen=True)
class InputUnit:
    """Source-column declaration and canonical calculation unit.

    A missing source label denotes a legacy numeric conversion or SI
    assumption, not evidence that the source file declares the effective unit.
    """

    column: str
    source_unit: str | None
    effective_unit: str
    factor: float


@dataclass(frozen=True)
class HydraulicSeries:
    """Aligned hydraulic observations for one event and location."""

    identity: EventIdentity
    times_hours: tuple[float, ...]
    discharge: tuple[float, ...] | None = None
    depth: tuple[float, ...] | None = None
    velocity: tuple[float, ...] | None = None
    input_units: tuple[InputUnit, ...] = field(default=(), kw_only=True)

    def __post_init__(self) -> None:
        """Check the time axis and alignment of supplied hydraulic values."""
        validate_time_axis(self.times_hours, max_gap_hours=None)
        for values in (self.discharge, self.depth, self.velocity):
            if values is not None and (
                len(values) != len(self.times_hours) or not all(isfinite(value) for value in values)
            ):
                msg = "Hydraulic observations must be finite and aligned"
                raise ValueError(msg)
        if self.depth is not None and any(value < 0 for value in self.depth):
            msg = "Water depth cannot be negative"
            raise ValueError(msg)


@dataclass(frozen=True)
class TrafficabilityPolicy:
    """Strict project-specific threshold; magnitude is opt-in.

    For depth-velocity, magnitude applies to velocity. Linear interpolation
    uses the sampled product, not separately interpolated depth and velocity.
    """

    criterion: Criterion
    threshold: float
    description: str
    magnitude: bool = False

    def __post_init__(self) -> None:
        """Check the criterion, threshold and policy description."""
        if not self.description.strip() or not isfinite(self.threshold):
            msg = "Policy requires a description and finite threshold"
            raise ValueError(msg)
        if self.criterion not in ("discharge", "depth", "velocity", "depth_velocity"):
            msg = "Unsupported criterion"
            raise ValueError(msg)
        if self.criterion == "depth" and self.magnitude:
            msg = "Magnitude is not applicable to nonnegative depth"
            raise ValueError(msg)

    @property
    def units(self) -> str:
        """Return the canonical units for the configured criterion."""
        return {"discharge": "m³/s", "depth": "m", "velocity": "m/s", "depth_velocity": "m²/s"}[self.criterion]

    def evaluate(self, series: HydraulicSeries) -> tuple[float, ...]:
        """Compute policy operands without inferring missing hydraulic states."""
        if self.criterion == "depth_velocity":
            if series.depth is None or series.velocity is None:
                msg = "Depth-velocity requires both hydraulic fields"
                raise ValueError(msg)
            values = tuple(
                depth * (abs(velocity) if self.magnitude else velocity)
                for depth, velocity in zip(series.depth, series.velocity, strict=True)
            )
        else:
            field = {"discharge": series.discharge, "depth": series.depth, "velocity": series.velocity}[self.criterion]
            if field is None:
                msg = f"Missing hydraulic field: {self.criterion}"
                raise ValueError(msg)
            values = tuple(abs(value) for value in field) if self.magnitude else field
        if not all(isfinite(value) for value in values):
            msg = "Policy operand must be finite"
            raise ValueError(msg)
        return values


@dataclass(frozen=True)
class ClosureAssessment:
    """Policy series, state, provenance and calculated interval results."""

    identity: EventIdentity
    times_hours: tuple[float, ...]
    criterion_values: tuple[float, ...]
    closed: tuple[bool, ...]
    criterion: str
    threshold: float
    units: str
    policy_description: str
    magnitude: bool
    result: ClosureResult
    input_units: tuple[InputUnit, ...] = field(default=(), kw_only=True)


def assess_trafficability(
    series: HydraulicSeries,
    policy: TrafficabilityPolicy,
    *,
    max_gap_hours: float | None,
    method: IntervalMethod = "linear",
) -> ClosureAssessment:
    """Assess one event using an explicit hydraulic closure criterion.

    Parameters
    ----------
    series : HydraulicSeries
        One event and location with aligned observations at increasing times
        in hours. Supply discharge in m³/s, depth in m or velocity in m/s as
        required by the policy.
    policy : TrafficabilityPolicy
        Documented project threshold in criterion units. Closure requires
        strict exceedance. For depth times velocity, units are m²/s and any
        magnitude policy applies to the velocity operand.
    max_gap_hours : float or None
        Positive finite limit on adjacent sample gaps in hours. Use None to
        accept any finite gap.
    method : {'linear', 'previous'}, default='linear'
        Interpolate threshold crossings in the sampled criterion, or hold
        each criterion value until the next observation.

    Returns
    -------
    ClosureAssessment
        Event and unit provenance, criterion and closed-state samples, and
        interval statistics in hours. Censored intervals give lower bounds
        on closure duration.

    Raises
    ------
    ValueError
        Missing or nonfinite policy operands, an invalid interval method or
        gaps exceeding the permitted spacing.

    Examples
    --------
    >>> from ryan_hydrology.functions.hydrology.roadway_closure import (
    ...     EventIdentity, HydraulicSeries, TrafficabilityPolicy, assess_trafficability,
    ... )
    >>> series = HydraulicSeries(EventIdentity("trial", "road"), (0, 1, 2), depth=(0, 2, 0))
    >>> policy = TrafficabilityPolicy("depth", 1.0, "synthetic threshold")
    >>> assess_trafficability(series, policy, max_gap_hours=1.0).result.total_hours
    1.0
    """
    values = policy.evaluate(series)
    result = calculate_closure_intervals(
        series.times_hours, values, policy.threshold, max_gap_hours=max_gap_hours, method=method
    )
    return ClosureAssessment(
        series.identity,
        series.times_hours,
        values,
        tuple(value > policy.threshold for value in values),
        policy.criterion,
        policy.threshold,
        policy.units,
        policy.description,
        policy.magnitude,
        result,
        input_units=series.input_units,
    )


def assess_explicit_state(
    series: HydraulicSeries,
    closed: tuple[bool, ...],
    *,
    policy_description: str,
    max_gap_hours: float | None,
) -> ClosureAssessment:
    """Calculate closure intervals from caller-defined Boolean states.

    Parameters
    ----------
    series : HydraulicSeries
        Event and location provenance with increasing observation times in
        hours. The supplied states determine closure.
    closed : tuple of bool
        One Boolean per observation. True means closed, and each state holds
        until the next sample.
    policy_description : str
        Nonblank provenance identifying the caller's closure rule.
    max_gap_hours : float or None
        Positive finite limit on adjacent sample gaps in hours. Use None to
        accept any finite gap.

    Returns
    -------
    ClosureAssessment
        Explicit states and interval statistics in hours, with censoring
        when a crossing lies outside the observation window. Criterion values
        encode open as 0 and closed as 1.

    Raises
    ------
    ValueError
        Invalid or misaligned states, missing policy description, invalid gap
        limit or unsupported observation gap.

    Examples
    --------
    >>> from ryan_hydrology.functions.hydrology.roadway_closure import (
    ...     EventIdentity, HydraulicSeries, assess_explicit_state,
    ... )
    >>> series = HydraulicSeries(EventIdentity("trial", "road"), (0, 1, 3))
    >>> assess_explicit_state(
    ...     series, (False, True, False), policy_description="synthetic state",
    ...     max_gap_hours=2.0
    ... ).result.total_hours
    2.0
    """
    if not policy_description.strip():
        msg = "Explicit state requires a policy description"
        raise ValueError(msg)
    result = calculate_state_intervals(series.times_hours, closed, max_gap_hours=max_gap_hours)
    return ClosureAssessment(
        series.identity,
        series.times_hours,
        tuple(float(state) for state in closed),
        closed,
        "explicit_state",
        0.5,
        "state (0=open, 1=closed)",
        policy_description,
        False,
        result,
        input_units=series.input_units,
    )
