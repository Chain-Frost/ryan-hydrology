"""Explicit complete-ensemble selection before frequency integration."""

from collections.abc import Sequence
from dataclasses import dataclass
from itertools import product
from math import isfinite
from typing import Literal

from ryan_core.functions import ensemble_settings as params
from ryan_core.functions.ensemble_statistics import EnsembleSummary

from .aatoc import FrequencyDuration
from .roadway_closure import ClosureAssessment, EventIdentity

TPStatistic = Literal["upper_median", "mean", "median", "median_lower", "median_upper"]


@dataclass(frozen=True)
class DesignEvent:
    """Closure summary, with source identity and calculation method."""

    frequency: float
    storm_duration_hours: float
    identity: EventIdentity
    closure_hours: float
    censored: bool
    policy_provenance: str

    @classmethod
    def from_assessment(
        cls, assessment: ClosureAssessment, *, frequency: float, storm_duration_hours: float
    ) -> "DesignEvent":
        """Keep small event summaries, not the underlying hydrographs."""
        provenance = (
            f"{assessment.policy_description}; {assessment.criterion}; threshold={assessment.threshold!r}; "
            f"units={assessment.units}; magnitude={assessment.magnitude}; "
            f"method={assessment.result.method}; max_gap_hours={assessment.result.max_gap_hours!r}"
        )
        return cls(
            frequency,
            storm_duration_hours,
            assessment.identity,
            assessment.result.total_hours,
            assessment.result.censored,
            provenance,
        )


@dataclass(frozen=True)
class DurationSelection:
    """Selected frequency point plus all contributing design events."""

    point: FrequencyDuration
    critical_storm_hours: float
    representative_tp: str | None
    tp_statistic: TPStatistic
    events: tuple[DesignEvent, ...]
    representative_hours: float | None = None
    ranking_hours: float | None = None
    policy: params.Policy | None = None


def _validate_events(events: Sequence[DesignEvent]) -> None:
    if not events:
        msg = "At least one design event is required"
        raise ValueError(msg)
    if any(not event.identity.source_directory.strip() for event in events):
        msg = "Design event requires a known source directory or explicit cohort scope"
        raise ValueError(msg)
    scopes = {
        (event.identity.source_directory, event.identity.location, event.identity.scenario, event.policy_provenance)
        for event in events
    }
    if len(scopes) != 1:
        msg = "Do not pool different source directories, locations, scenarios or policies"
        raise ValueError(msg)
    for event in events:
        if (
            event.censored
            or not isfinite(event.closure_hours)
            or event.closure_hours < 0
            or not event.identity.source.strip()
            or not event.identity.location.strip()
            or not event.policy_provenance.strip()
        ):
            msg = "Design event requires uncensored finite closure and source/policy provenance"
            raise ValueError(msg)


def annualisation_policy(
    tp_statistic: TPStatistic,
    *,
    statistic: params.Statistic | None = None,
    representative: params.Representative | None = None,
    critical_ranking: params.CriticalRanking | None = None,
) -> params.Policy:
    """Resolve temporal-pattern statistics, representatives and ranking.

    Parameters
    ----------
    tp_statistic : TPStatistic
        Legacy statistic selector. Both 'upper_median' and 'median_upper'
        default to the upper-middle representative. 'median_lower' defaults
        to the lower middle, and 'mean' and 'median' have no representative.
    statistic : params.Statistic or None, optional
        Explicit statistic for the ensemble of closure durations.
    representative : params.Representative or None, optional
        Explicit policy for choosing a representative temporal pattern.
    critical_ranking : params.CriticalRanking or None, optional
        Explicit measure for ranking storm durations.

    Returns
    -------
    params.Policy
        Resolved settings. Overrides apply independently, so choosing an
        explicit statistic retains the legacy representative unless overridden.

    Raises
    ------
    ValueError
        An unrecognised setting or an incompatible ranking and representative.

    Examples
    --------
    >>> from ryan_hydrology.functions.hydrology.aatoc_selection import annualisation_policy
    >>> annualisation_policy("upper_median").statistic.value
    'median_upper'
    """
    method = params.STAT.MEDIAN_UPPER if tp_statistic == "upper_median" else params.STAT(tp_statistic)
    default_rep = {
        params.STAT.MEDIAN_LOWER: params.REP.LOWER_MIDDLE,
        params.STAT.MEDIAN_UPPER: params.REP.UPPER_MIDDLE,
    }.get(method, params.REP.NONE)
    return params.policy(
        statistic, representative, critical_ranking, default_statistic=method, default_representative=default_rep
    )


def select_critical_durations(
    events: Sequence[DesignEvent],
    *,
    expected_frequencies: Sequence[float],
    expected_storm_hours: Sequence[float],
    expected_tps: Sequence[str],
    tp_statistic: TPStatistic = "upper_median",
    statistic: params.Statistic | None = None,
    representative: params.Representative | None = None,
    critical_ranking: params.CriticalRanking | None = None,
) -> tuple[DurationSelection, ...]:
    """Select a critical duration at each frequency in a complete design grid.

    Parameters
    ----------
    events : sequence of DesignEvent
        Uncensored, finite, nonnegative closure durations in hours. Each event
        includes source and policy evidence. All share one source directory
        or explicit cohort scope, location, scenario and closure policy.
    expected_frequencies : sequence of float
        Unique finite nonnegative frequencies in a common coordinate. This
        selection sorts the coordinates and does not convert them.
    expected_storm_hours : sequence of float
        Unique finite positive storm durations in hours.
    expected_tps : sequence of str
        Unique nonblank temporal pattern identifiers.
    tp_statistic : TPStatistic, default='upper_median'
        Legacy setting for the statistic and default representative.
    statistic : params.Statistic or None, optional
        Override for the statistic applied to all temporal patterns,
        including those with zero closure hours.
    representative : params.Representative or None, optional
        Override for the rule that identifies a representative pattern.
    critical_ranking : params.CriticalRanking or None, optional
        Override for the measure used to compare storm durations.

    Returns
    -------
    tuple of DurationSelection
        Selections in ascending frequency order. Each contains the closure
        statistic used for annualisation, controlling duration in hours,
        ranking value, optional representative and all events at that frequency.

    Raises
    ------
    ValueError
        Invalid settings, censored or mixed-cohort events, an invalid expected
        grid or missing, duplicate or unexpected event members.

    Notes
    -----
    Ranking ties select the shortest storm. Temporal patterns are evaluated in
    sorted identifier order for stable representative selection.

    Examples
    --------
    >>> from ryan_hydrology.functions.hydrology.roadway_closure import EventIdentity
    >>> from ryan_hydrology.functions.hydrology.aatoc_selection import DesignEvent, select_critical_durations
    >>> identity = EventIdentity("event", "road", tp="TP01", source_directory="trial")
    >>> event = DesignEvent(0.1, 2.0, identity, 1.0, False, "reviewed threshold")
    >>> selection, = select_critical_durations(
    ...     [event], expected_frequencies=[0.1], expected_storm_hours=[2.0],
    ...     expected_tps=["TP01"]
    ... )
    >>> selection.critical_storm_hours, selection.point.closure_hours
    (2.0, 1.0)
    """
    policy = annualisation_policy(
        tp_statistic, statistic=statistic, representative=representative, critical_ranking=critical_ranking
    )
    selected_statistic: TPStatistic = tp_statistic if statistic is None else policy.statistic.value
    _validate_events(events)
    if not all(isfinite(frequency) and frequency >= 0 for frequency in expected_frequencies):
        msg = "Invalid expected frequencies"
        raise ValueError(msg)
    if not all(isfinite(hours) and hours > 0 for hours in expected_storm_hours):
        msg = "Invalid expected storm durations"
        raise ValueError(msg)
    expected = set(product(expected_frequencies, expected_storm_hours, expected_tps))
    if (
        not expected
        or any(not tp.strip() for tp in expected_tps)
        or len(expected) != len(expected_frequencies) * len(expected_storm_hours) * len(expected_tps)
    ):
        msg = "Expected cohort must be nonempty and unique"
        raise ValueError(msg)
    observed = {(event.frequency, event.storm_duration_hours, event.identity.tp): event for event in events}
    if len(observed) != len(events) or observed.keys() != expected:
        msg = "Missing, duplicate or unexpected frequency/duration/TP members"
        raise ValueError(msg)

    selections: list[DurationSelection] = []
    for frequency in sorted(expected_frequencies):
        candidates: list[tuple[float, float, EnsembleSummary, str | None]] = []
        for hours in sorted(expected_storm_hours):
            members = tuple(observed[frequency, hours, tp] for tp in sorted(expected_tps))
            summary = policy.summarise([event.closure_hours for event in members])
            tp = members[summary.index].identity.tp if summary.index is not None else None
            candidates.append((summary.ranking_value(policy.critical_ranking.value), hours, summary, tp))
        rank, hours, summary, tp = max(candidates, key=lambda candidate: candidate[0])
        scope = tuple(event for event in events if event.frequency == frequency)
        description = (
            f"{scope[0].identity.location}; {scope[0].identity.scenario}; "
            f"{scope[0].policy_provenance}; {selected_statistic}; critical storm={hours!r} h; TP={tp!r}; "
            f"representative={policy.representative}; ranking={policy.critical_ranking}"
        )
        point = FrequencyDuration(frequency, summary.value, description)
        selections.append(
            DurationSelection(point, hours, tp, selected_statistic, scope, summary.selected_value, rank, policy)
        )
    return tuple(selections)
