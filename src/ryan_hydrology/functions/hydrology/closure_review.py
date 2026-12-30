"""Observed road closure endpoints across one explicitly scheduled event population."""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from math import isfinite

from ryan_core.functions.project_criteria import Assessment, Criterion, Observation, assess_project

from .closure_intervals import IntervalMethod
from .roadway_closure import ClosureAssessment, HydraulicSeries, TrafficabilityPolicy, assess_trafficability


@dataclass(frozen=True, slots=True)
class ClosureReview:
    """Observed endpoints can coexist with gaps. A reversal invalidates a single bracket."""

    assessment: Assessment
    aep_percent: dict[str, float]
    events: dict[str, ClosureAssessment]
    rejected: dict[str, str]
    rarest_open_pct: float | None
    most_frequent_closed_pct: float | None

    @property
    def reversal(self) -> bool:
        """Whether a rarer observed event stayed open after a more frequent closure."""
        return (
            self.rarest_open_pct is not None
            and self.most_frequent_closed_pct is not None
            and self.rarest_open_pct < self.most_frequent_closed_pct
        )


def _index(
    series: Sequence[HydraulicSeries], planned: Mapping[str, float], location: str
) -> dict[str, HydraulicSeries]:
    indexed: dict[str, HydraulicSeries] = {}
    cohorts: set[tuple[str, str, str]] = set()
    for event in series:
        identity = event.identity
        if identity.location != location or identity.aep not in planned or identity.aep in indexed:
            msg = f"Unplanned or duplicate road observation at {identity.location!r} for {identity.aep!r}"
            raise ValueError(msg)
        cohorts.add((identity.scenario, identity.duration, identity.tp))
        indexed[identity.aep] = event
    if len(cohorts) > 1:
        msg = "Use one scenario, duration and temporal pattern per road review"
        raise ValueError(msg)
    return indexed


def review_road_closures(
    series: Sequence[HydraulicSeries],
    policy: TrafficabilityPolicy,
    *,
    location: str,
    aep_percent: Mapping[str, float],
    max_gap_hours: float,
    method: IntervalMethod = "linear",
) -> ClosureReview:
    """Summarise sampled road closures over a scheduled event population.

    Parameters
    ----------
    series : sequence of HydraulicSeries
        Observations for a single location, scenario, duration and temporal
        pattern. Each series uses hours and joins one scheduled case by its
        AEP label. Observations that fail source or trafficability checks
        are recorded as rejected cases.
    policy : TrafficabilityPolicy
        Project threshold, hydraulic criterion and source. Equality counts as
        open. A sampled exceedance counts even at a censored endpoint.
    location : str
        Expected road segment.
    aep_percent : mapping of str to float
        Opaque event labels mapped to distinct annual exceedance probabilities
        in percent, in the interval (0, 100].
    max_gap_hours : float
        Positive, justified upper bound on adjacent sample spacing in hours.
    method : {"linear", "previous"}, optional
        Interval calculation using linear interpolation or the previous
        observation held constant between samples.

    Returns
    -------
    ClosureReview
        Sampled peak checks, intervals and rejection reasons, with the
        rarest observed open case (lowest open AEP percent) and the most
        frequent observed closed case (highest closed AEP percent), where
        available. Each endpoint is None if no case has that outcome.

    Raises
    ------
    ValueError
        Invalid schedule, configuration, mixed cohorts or ambiguous identities.

    Notes
    -----
    A missing or rejected case withholds the governing event. Censored
    durations are lower bounds. A reversal, where a rarer event stays
    open after a more frequent closure, prevents treating the observed
    endpoints as a single bracket. The observations provide evidence for
    the reviewed cohort only. This procedure estimates neither design
    immunity nor an interpolated event frequency.

    Examples
    --------
    >>> from ryan_hydrology.functions.hydrology.closure_review import review_road_closures
    >>> from ryan_hydrology.functions.hydrology.roadway_closure import EventIdentity
    >>> from ryan_hydrology.functions.hydrology.roadway_closure import HydraulicSeries, TrafficabilityPolicy
    >>> road = HydraulicSeries(EventIdentity("Test", "R", aep="A"), (0, 1), depth=(0, 0.2))
    >>> review = review_road_closures([road], TrafficabilityPolicy("depth", 0.2, "Test rule"),
    ...     location="R", aep_percent={"A": 10, "B": 5}, max_gap_hours=1)
    >>> review.rarest_open_pct, review.assessment.unverified_cases
    (10, ('B',))
    """
    if (
        type(max_gap_hours) not in (int, float)
        or not isfinite(max_gap_hours)
        or max_gap_hours <= 0
        or method not in ("linear", "previous")
    ):
        msg = "Supply a positive finite maximum gap in hours and a valid interval method"
        raise ValueError(msg)
    if any(type(p) not in (int, float) or not 0 < p <= 100 for p in aep_percent.values()) or len(
        set(aep_percent.values())
    ) != len(aep_percent):
        msg = "Supply distinct AEP percentages in (0, 100]"
        raise ValueError(msg)
    rule = Criterion(
        rule_id="observed-road-peak",
        asset=location,
        metric=policy.criterion,
        unit=policy.units,
        operator="<=",
        limit=policy.threshold,
        clause=policy.description,
        cases=tuple(aep_percent),
    )
    indexed = _index(series, aep_percent, location)
    events: dict[str, ClosureAssessment] = {}
    rejected: dict[str, str] = {}
    observations: list[Observation] = []
    for case, event in indexed.items():
        if not event.identity.source.strip():
            rejected[case] = "Missing source"
            continue
        try:
            result = assess_trafficability(event, policy, max_gap_hours=max_gap_hours, method=method)
        except ValueError as exc:
            rejected[case] = str(exc)
            continue
        events[case] = result
        observations.append(
            Observation(
                asset=location,
                metric=rule.metric,
                case=case,
                unit=rule.unit,
                value=max(result.criterion_values),
                source=event.identity.source,
            )
        )
    (assessment,) = assess_project((rule,), observations)
    opened = min((aep_percent[c.case] for c in assessment.checks if c.status == "pass"), default=None)
    closed = max((aep_percent[c.case] for c in assessment.checks if c.status == "fail"), default=None)
    return ClosureReview(assessment, dict(aep_percent), events, rejected, opened, closed)
