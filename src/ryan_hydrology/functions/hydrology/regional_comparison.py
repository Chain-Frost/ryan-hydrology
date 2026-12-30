"""Support regional flood-method comparisons and trace the factors used.

Flows in a comparison are recorded in cubic metres per second and are
comparison-only values. The caller supplies verified source factor knots.

Examples
--------
>>> result = interpolate(((10.0, 1.0), (20.0, 2.0)), 15.0, "linear", axis_unit="km²")
>>> (result.value, result.weight, result.axis_unit)
(1.5, 0.5, 'km²')
"""

from dataclasses import dataclass, field
from itertools import pairwise
from math import exp, isfinite, log
from re import fullmatch
from typing import Literal

from .regional_schema import CATCHMENT_INPUT_UNITS
from .units import convert_value

Interpolation = Literal["linear", "semi-log", "log-log"]
FLOW_UNIT = "m³/s"
_COMPOSITE_AREA_UNIT = "km² √(m/km)"
_TRACE_UNITS = {
    **CATCHMENT_INPUT_UNITS,
    "area_sqrt_eas": _COMPOSITE_AREA_UNIT,
    "area_sqrt_slope": _COMPOSITE_AREA_UNIT,
    "length_times_eas_m": "m",
    "clearing_percent": "%",
    "clearing_min_percent": "%",
    "clearing_max_percent": "%",
    "shape": "dimensionless",
    "shape_raw": "dimensionless",
    "shape_effective": "dimensionless",
    "shape_l2_over_a": "dimensionless",
    "reference_coefficient": "dimensionless",
    "event_coefficient": "dimensionless",
    "duration_hours": "h",
    "intensity_mm_per_hour": "mm/h",
    "area_lo": "km²",
    "area_hi": "km²",
    "area_ratio": "dimensionless",
    "factor": "dimensionless",
    "factor_lo": "dimensionless",
    "factor_hi": "dimensionless",
    "weight": "dimensionless",
}


def fringe_warning(reference: str) -> tuple[str, ...]:
    """Format the provenance warning for a fringe-region comparison.

    Parameters
    ----------
    reference : str
        Reference identifying the fringe use outside the nominated region.

    Returns
    -------
    tuple of str
        One warning with the supplied reference, or an empty tuple for
        a blank reference.
    """
    return ("Fringe comparison outside nominated region: " + reference,) if reference.strip() else ()


@dataclass(frozen=True)
class Factor:
    """Record an interpolated factor and its source knots, mode and weight."""

    value: float
    lower: float
    upper: float
    lower_factor: float
    upper_factor: float
    weight: float
    interpolation: str
    axis_unit: str | None = field(default=None, kw_only=True)


def interpolate(
    nodes: tuple[tuple[float, float], ...], x: float, mode: Interpolation, *, axis_unit: str | None = None
) -> Factor:
    """Interpolate a factor within verified source knots.

    Parameters
    ----------
    nodes : tuple of tuple of float
        Ordered pairs of finite axis values and positive finite dimensionless
        factors. Axis values must increase strictly and be positive for log modes.
    x : float
        Finite interpolation position in the same units as the knot axis.
    mode : {'linear', 'semi-log', 'log-log'}
        Use linear axes, a logarithmic input axis, or logarithmic input and
        factor axes, respectively.
    axis_unit : str or None
        Input-axis unit to carry into the trace.

    Returns
    -------
    Factor
        Factor value and its bracketing knots, interpolation weight and mode.
        Exact knot matches return the source factor and a zero weight.

    Raises
    ------
    ValueError
        If knots, position or mode are invalid, or the position requires extrapolation.
    """
    if not nodes or type(x) not in (float, int) or not isfinite(x):
        msg = "Missing nodes or invalid interpolation position"
        raise ValueError(msg)
    if any(not isfinite(a) or not isfinite(b) or b <= 0 or (mode != "linear" and a <= 0) for a, b in nodes) or any(
        first[0] >= second[0] for first, second in pairwise(nodes)
    ):
        msg = "Require ordered nodes and positive factors"
        raise ValueError(msg)
    if mode not in ("linear", "semi-log", "log-log"):
        msg = "Unknown interpolation"
        raise ValueError(msg)
    for pos, y in nodes:
        if x == pos:
            return Factor(y, pos, pos, y, y, 0.0, "node", axis_unit=axis_unit)
    for (lo, a), (hi, b) in pairwise(nodes):
        if lo < x < hi:
            t = (x - lo) / (hi - lo) if mode == "linear" else log(x / lo) / log(hi / lo)
            value = exp(log(a) + t * log(b / a)) if mode == "log-log" else a + t * (b - a)
            return Factor(value, lo, hi, a, b, t, mode, axis_unit=axis_unit)
    msg = "Outside verified factor knots"
    raise ValueError(msg)


@dataclass(frozen=True)
class Comparison:
    """Record a comparison flow in cubic metres per second with source evidence."""

    catchment_id: str
    method: str
    source_ari_years: int
    source_locator: str
    flow_m3s: float
    inputs: tuple[tuple[str, float], ...]
    references: tuple[str, ...]
    factor: Factor | None = None
    warnings: tuple[str, ...] = ()
    status: Literal["COMPARISON_ONLY"] = field(default="COMPARISON_ONLY", init=False)
    flow_unit: str = field(default=FLOW_UNIT, init=False)

    def __post_init__(self) -> None:
        """Validate the comparison flow and numerical inputs."""
        if (
            isinstance(self.flow_m3s, bool)
            or not isfinite(self.flow_m3s)
            or self.flow_m3s <= 0
            or any(not isfinite(v) for _, v in self.inputs)
        ):
            msg = "Invalid numerical result"
            raise ValueError(msg)

    def flow_in(self, unit: str) -> float:
        """Return the discharge in a compatible flow unit without altering the saved comparison."""
        return convert_value(self.flow_m3s, FLOW_UNIT, unit)

    def trace_unit(self, name: str) -> str | None:
        """Return the effective unit of a known trace term or interpolation field."""
        group, separator, member = name.partition(".")
        if group == "factor" and separator:
            if member in ("lower", "upper"):
                return self.factor.axis_unit if self.factor else None
            return "dimensionless" if member in ("value", "lower_factor", "upper_factor", "weight") else None
        key = member if separator else name
        if key == "predictor":
            return {"GF-L12-S": _COMPOSITE_AREA_UNIT, "GF-L12-N": "km²"}.get(self.method)
        if key.endswith("_deg"):
            return "degree"
        if key.endswith("_m3s"):
            return self.flow_unit
        if key.endswith("_ari_years"):
            return "year"
        if key.endswith("_exponent"):
            return "dimensionless"
        if key == "declared_rainfall_depth_mm" or fullmatch(r"rain_\d+min_\d+ari_mm", key):
            return "mm"
        return _TRACE_UNITS.get(key)
