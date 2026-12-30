"""Compare planar catchment areas for physical quality assurance.

Supply areas from one projected coordinate reference system with metre units.

Examples
--------
>>> comparison = compare_areas(75.0, 75.0, 50.0)
>>> (comparison.extra_m2, comparison.missed_m2, comparison.iou)
(25.0, 25.0, 0.5)
"""

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class AreaComparison:
    """Areas in square metres; signed percentage relative to the reference."""

    reference_area_m2: float
    derived_area_m2: float
    intersection_m2: float
    union_m2: float
    extra_m2: float
    missed_m2: float
    symmetric_difference_m2: float
    area_difference_pct: float
    iou: float


def compare_areas(reference_m2: float, derived_m2: float, intersection_m2: float) -> AreaComparison:
    """Compare nonempty polygons measured in one projected metre CRS.

    Parameters
    ----------
    reference_m2 : float
        Positive reference polygon area in square metres.
    derived_m2 : float
        Positive derived polygon area in square metres.
    intersection_m2 : float
        Polygon overlap area in square metres, from zero to the smaller area.

    Returns
    -------
    AreaComparison
        Intersection, union, extra, missed and symmetric difference in square
        metres, signed percentage area difference relative to the reference,
        and dimensionless intersection-over-union.

    Raises
    ------
    ValueError
        If inputs are invalid or a derived area or percentage is nonfinite.
    """
    if not all(math.isfinite(v) for v in (reference_m2, derived_m2, intersection_m2)):
        msg = "Nonfinite comparison areas"
        raise ValueError(msg)
    if reference_m2 <= 0 or derived_m2 <= 0 or not 0 <= intersection_m2 <= min(reference_m2, derived_m2):
        msg = "Invalid comparison areas"
        raise ValueError(msg)
    extra, missed = derived_m2 - intersection_m2, reference_m2 - intersection_m2
    union = reference_m2 + extra
    difference = 100 * ((derived_m2 - reference_m2) / reference_m2)
    if not all(math.isfinite(v) for v in (union, extra + missed, difference)):
        msg = "Nonfinite derived comparison"
        raise ValueError(msg)
    return AreaComparison(
        reference_m2,
        derived_m2,
        intersection_m2,
        union,
        extra,
        missed,
        extra + missed,
        difference,
        intersection_m2 / union,
    )


def exceeds_review_limits(comparison: AreaComparison, *, max_abs_area_difference_pct: float, min_iou: float) -> bool:
    """Check catchment area and overlap against supplied review limits.

    Parameters
    ----------
    comparison : AreaComparison
        Valid comparison of reference and derived areas in square metres.
    max_abs_area_difference_pct : float
        Maximum permitted absolute area difference as a nonnegative percentage
        relative to the reference area.
    min_iou : float
        Minimum permitted dimensionless intersection-over-union, in [0, 1].

    Returns
    -------
    bool
        True if the absolute area difference exceeds its limit or overlap
        falls below its limit. Exact equality satisfies either limit.

    Raises
    ------
    ValueError
        If either limit is outside its range or nonfinite.
    """
    if not math.isfinite(max_abs_area_difference_pct) or max_abs_area_difference_pct < 0:
        msg = "Invalid maximum absolute area difference"
        raise ValueError(msg)
    if not math.isfinite(min_iou) or not 0 <= min_iou <= 1:
        msg = "Invalid minimum IoU"
        raise ValueError(msg)
    return abs(comparison.area_difference_pct) > max_abs_area_difference_pct or comparison.iou < min_iou
