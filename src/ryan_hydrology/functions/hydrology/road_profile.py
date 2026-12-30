"""Locate candidate sags in a sampled road crest profile."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True, slots=True)
class RoadSag:
    """Describe a low plateau along the sampled road crest.

    Attributes
    ----------
    first_station, last_station : int
        Inclusive zero-based sample indices in increasing chainage order.
    elevation_m : float
        Plateau level in metres on the input datum.
    left_rise_m, right_rise_m : float
        Height above the plateau at the preceding and following samples, in metres.
    """

    first_station: int
    last_station: int
    elevation_m: float
    left_rise_m: float
    right_rise_m: float


def road_sags(elevations_m: NDArray[np.float64]) -> tuple[RoadSag, ...]:
    """Find contiguous interior low plateaux bounded by higher sampled levels.

    Parameters
    ----------
    elevations_m : numpy.ndarray
        One-dimensional crest elevations in metres in increasing chainage order. NaN
        breaks the profile into independent runs. Each exactly level plateau
        must be lower than the immediately preceding and following stations.

    Returns
    -------
    tuple[RoadSag, ...]
        Low plateaux in route order. A single station can be a plateau.
        The rises are elevations above the low point at the first stations
        outside its plateau. Endpoints and NoData edges have no two-sided sag.

    Raises
    ------
    ValueError
        If the profile is not one-dimensional or contains infinity.

    Examples
    --------
    A level low at indices 1 and 2 in [8, 6, 6, 9] has rises 2 m and 3 m.
    >>> import numpy as np
    >>> from ryan_hydrology.functions.hydrology.road_profile import road_sags
    >>> sag, = road_sags(np.array([8., 6., 6., 9.]))
    >>> sag.first_station, sag.last_station, sag.left_rise_m, sag.right_rise_m
    (1, 2, 2.0, 3.0)
    """
    if elevations_m.ndim != 1 or np.any(np.isinf(elevations_m)):
        msg = "Expected a one-dimensional profile of finite elevations or NaN"
        raise ValueError(msg)

    results: list[RoadSag] = []
    start = 0
    size = elevations_m.size
    while start < size:
        end = start + 1
        level = float(elevations_m[start])
        while end < size and elevations_m[end] == level:
            end += 1
        if start > 0 and end < size and elevations_m[start - 1] > level and elevations_m[end] > level:
            results.append(
                RoadSag(
                    first_station=start,
                    last_station=end - 1,
                    elevation_m=level,
                    left_rise_m=float(elevations_m[start - 1]) - level,
                    right_rise_m=float(elevations_m[end]) - level,
                )
            )
        start = end
    return tuple(results)
