"""Calculate threshold closures over the observed time axis in hours.

Equality is open. Linear interpolation is applied only between adjacent valid
samples. Previous-sample hold is a distinct method. The observation endpoints
bound the reported intervals, and censored endpoints mark unknown crossings.

Examples
--------
>>> result = calculate_closure_intervals(
...     [0.0, 1.0, 2.0], [0.0, 2.0, 0.0], 1.0, max_gap_hours=1.0
... )
>>> (result.first_closure_hours, result.final_reopening_hours, result.total_hours)
(0.5, 1.5, 1.0)
"""

from collections.abc import Sequence
from dataclasses import dataclass
from itertools import pairwise
from math import fsum, isfinite, sqrt, ulp
from typing import Literal

IntervalMethod = Literal["linear", "previous"]


@dataclass(frozen=True)
class ClosureInterval:
    """One observed closure period; endpoint flags indicate unknown actual crossings."""

    start_hours: float
    end_hours: float
    start_censored: bool
    end_censored: bool

    @property
    def duration_hours(self) -> float:
        """Return the interval length in hours."""
        return self.end_hours - self.start_hours


@dataclass(frozen=True)
class ClosureResult:
    """Observed-window statistics; censored durations are lower bounds."""

    observation_start_hours: float
    observation_end_hours: float
    method: IntervalMethod
    max_gap_hours: float | None
    intervals: tuple[ClosureInterval, ...]

    @property
    def total_hours(self) -> float:
        """Return cumulative observed closure duration in hours."""
        return fsum(interval.duration_hours for interval in self.intervals)

    @property
    def longest_hours(self) -> float:
        """Return the longest observed closure duration in hours."""
        return max((interval.duration_hours for interval in self.intervals), default=0.0)

    @property
    def closure_count(self) -> int:
        """Return the number of observed closure intervals."""
        return len(self.intervals)

    @property
    def first_closure_hours(self) -> float | None:
        """Return the first closure time in hours if its start is known."""
        if not self.intervals or self.intervals[0].start_censored:
            return None
        return self.intervals[0].start_hours

    @property
    def final_reopening_hours(self) -> float | None:
        """Return the final reopening time in hours if its end is known."""
        if not self.intervals or self.intervals[-1].end_censored:
            return None
        return self.intervals[-1].end_hours

    @property
    def censored(self) -> bool:
        """Indicate whether any interval has an unknown crossing."""
        return any(interval.start_censored or interval.end_censored for interval in self.intervals)


def validate_time_axis(times_hours: Sequence[float], *, max_gap_hours: float | None) -> None:
    """Validate the observed time axis and its maximum supported gap.

    Parameters
    ----------
    times_hours : sequence of float
        Nonempty, finite observations in hours in strictly increasing order.
    max_gap_hours : float or None
        Positive, finite upper bound on spacing in hours. Use None to accept
        all finite adjacent gaps.

    Raises
    ------
    ValueError
        If observations are empty, nonfinite or unordered, the span is nonfinite,
        the gap limit is invalid or an adjacent gap exceeds the limit.

    Notes
    -----
    The spacing comparison allows for floating-point rounding. If expected
    cadence is known, supply the maximum supported gap to detect missing samples.
    """
    if max_gap_hours is not None and (not isfinite(max_gap_hours) or max_gap_hours <= 0):
        msg = "Maximum supported gap must be finite and positive"
        raise ValueError(msg)
    if len(times_hours) == 0 or not all(isfinite(time) for time in times_hours):
        msg = "Time axis must be nonempty and finite"
        raise ValueError(msg)
    if not isfinite(times_hours[-1] - times_hours[0]):
        msg = "Observation span must be finite"
        raise ValueError(msg)
    for left, right in pairwise(times_hours):
        gap = right - left
        if not isfinite(gap) or gap <= 0:
            msg = "Time axis must be strictly increasing with finite gaps"
            raise ValueError(msg)
        if max_gap_hours is not None and gap > max_gap_hours:
            # Round-to-nearest contributes at most half an ulp per input and subtraction.
            rounding_bound = (ulp(left) + ulp(right) + ulp(gap) + ulp(max_gap_hours)) / 2
            # Keep roughly half the float precision relative to the cadence at large offsets.
            cadence_bound = max_gap_hours * sqrt(ulp(1.0))
            if gap - max_gap_hours > min(rounding_bound, cadence_bound):
                msg = f"Unsupported observation gap: {gap} hours exceeds {max_gap_hours}"
                raise ValueError(msg)


def _crossing(left_time: float, right_time: float, left_value: float, right_value: float, threshold: float) -> float:
    # Scale only if subtraction would overflow. Threshold is bracketed.
    left_distance = abs(left_value - threshold)
    right_distance = abs(right_value - threshold)
    if not isfinite(left_distance + right_distance):
        scale = max(abs(left_value), abs(right_value), abs(threshold))
        left_distance = abs(left_value / scale - threshold / scale)
        right_distance = abs(right_value / scale - threshold / scale)
    fraction = left_distance / (left_distance + right_distance)
    return left_time + fraction * (right_time - left_time)


def calculate_closure_intervals(
    times_hours: Sequence[float],
    values: Sequence[float],
    threshold: float,
    *,
    max_gap_hours: float | None,
    method: IntervalMethod = "linear",
) -> ClosureResult:
    """Calculate contiguous periods of strict threshold exceedance.

    Parameters
    ----------
    times_hours : sequence of float
        Nonempty, finite observation times in hours in strictly increasing order.
    values : sequence of float
        Finite samples at the observation times, in the same units as the threshold.
    threshold : float
        Finite threshold. Equality is open and can separate two closures.
    max_gap_hours : float or None
        Positive finite maximum supported sample spacing in hours. Use None
        to accept all finite adjacent gaps.
    method : {'linear', 'previous'}, default='linear'
        Interpolate crossings between adjacent samples or hold the previous
        sampled state until the next observation.

    Returns
    -------
    ClosureResult
        Intervals, endpoints and derived duration statistics in hours. An
        interval exceeding the observation window is censored at that endpoint,
        so its reported duration is a lower bound. A single observation
        can register a closure with zero duration.

    Raises
    ------
    ValueError
        If data, gap limits, threshold or method are invalid.
    """
    validate_time_axis(times_hours, max_gap_hours=max_gap_hours)
    if len(values) != len(times_hours) or not all(isfinite(value) for value in values):
        msg = "Hydraulic values must be finite and match the time axis"
        raise ValueError(msg)
    if not isfinite(threshold) or method not in ("linear", "previous"):
        msg = "Invalid threshold or interval method"
        raise ValueError(msg)

    def boundary(index: int) -> float:
        if method == "previous":
            return times_hours[index]
        return _crossing(times_hours[index - 1], times_hours[index], values[index - 1], values[index], threshold)

    intervals: list[ClosureInterval] = []
    start: int | None = None
    for index, value in enumerate(values):
        if value > threshold:
            if start is None:
                start = index
        elif start is not None:
            intervals.append(
                ClosureInterval(times_hours[0] if start == 0 else boundary(start), boundary(index), start == 0, False)
            )
            start = None
    if start is not None:
        intervals.append(
            ClosureInterval(times_hours[0] if start == 0 else boundary(start), times_hours[-1], start == 0, True)
        )
    return ClosureResult(times_hours[0], times_hours[-1], method, max_gap_hours, tuple(intervals))


def _state_as_number(state: object) -> float:
    if not isinstance(state, bool):
        msg = "Closure states must be booleans"
        raise ValueError(msg)
    return float(state)


def calculate_state_intervals(
    times_hours: Sequence[float], closed: Sequence[bool], *, max_gap_hours: float | None
) -> ClosureResult:
    """Calculate closure intervals from observed trafficability states.

    Parameters
    ----------
    times_hours : sequence of float
        Nonempty, finite observation times in hours in strictly increasing order.
    closed : sequence of bool
        One explicit state per observation, with True denoting closure. Each
        state is held until the next observation.
    max_gap_hours : float or None
        Positive finite maximum supported sample spacing in hours. Use None
        to accept all finite adjacent gaps.

    Returns
    -------
    ClosureResult
        Observed-window closure intervals in hours, with censoring flags for
        unknown crossings at the observation boundaries.

    Raises
    ------
    ValueError
        If the time axis is invalid or states are not matching booleans.
    """
    return calculate_closure_intervals(
        times_hours, [_state_as_number(state) for state in closed], 0.5, max_gap_hours=max_gap_hours, method="previous"
    )


def sampled_exceedance_hours(values: Sequence[float], threshold: float, timestep_hours: float) -> float:
    """Calculate the legacy sample-count exceedance metric in hours.

    Parameters
    ----------
    values : sequence of float
        Nonempty, finite samples in the same units as the threshold.
    threshold : float
        Finite threshold. Only strictly greater samples contribute.
    timestep_hours : float
        Positive finite interval in hours assigned to each counted sample.

    Returns
    -------
    float
        Number of exceeding samples multiplied by the timestep in hours.
        Endpoint samples each count in full, so the result can exceed the
        observation span.

    Raises
    ------
    ValueError
        If inputs or the computed duration are invalid.
    """
    if not isfinite(timestep_hours) or timestep_hours <= 0:
        msg = "Sampled exceedance requires a positive finite timestep"
        raise ValueError(msg)
    if not isfinite(threshold) or len(values) == 0 or not all(isfinite(value) for value in values):
        msg = "Sampled exceedance requires a finite threshold and nonempty finite values"
        raise ValueError(msg)
    duration = sum(value > threshold for value in values) * timestep_hours
    if not isfinite(duration):
        msg = "Sampled exceedance duration must be finite"
        raise ValueError(msg)
    return duration
