"""Convert hydrological frequencies to annual exceedance probability.

The Bureau of Meteorology Design Rainfalls probability table describes
the probability conventions. Annual '1 in X' labels are reciprocals of
annual probabilities. Partial-duration mean intervals require a Poisson
model for event counts. Conversions apply no tabular rounding.

References
----------
Bureau of Meteorology, Design Rainfalls.
https://www.bom.gov.au/water/designRainfalls/

Examples
--------
>>> aep_fraction_to_percent(0.125)
12.5
>>> aep_percent_to_fraction(12.5)
0.125
"""

from __future__ import annotations

from math import expm1, isfinite, log1p
from typing import Literal

Basis = Literal["partial", "annual"]


def _positive(value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not isfinite(value) or value <= 0:
        msg = "Expected a finite positive frequency or interval"
        raise ValueError(msg)
    return value


def _aep_value(value: object, *, upper: int, unit: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not 0 <= value <= upper:
        msg = f"AEP {unit} must be a finite number between 0 and {upper}"
        raise ValueError(msg)
    return value


def aep_fraction_to_percent(aep_fraction: float) -> float:
    """Express an annual exceedance probability fraction as a percentage.

    Parameters
    ----------
    aep_fraction : float
        Annual exceedance probability as a dimensionless fraction in [0, 1].

    Returns
    -------
    float
        Annual exceedance probability in percent in [0, 100].

    Raises
    ------
    ValueError
        If the input is Boolean, nonnumeric or outside the allowed range.
    """
    return 100.0 * _aep_value(aep_fraction, upper=1, unit="fraction")


def aep_percent_to_fraction(aep_percent: float) -> float:
    """Express an annual exceedance probability percentage as a fraction.

    Parameters
    ----------
    aep_percent : float
        Annual exceedance probability in percent in [0, 100].

    Returns
    -------
    float
        Dimensionless annual exceedance probability fraction in [0, 1].

    Raises
    ------
    ValueError
        If the input is Boolean, nonnumeric, out of range, or a positive
        probability too small to represent as a nonzero fractional float.
    """
    fraction = _aep_value(aep_percent, upper=100, unit="percent") / 100.0
    if fraction == 0 and aep_percent > 0:
        msg = "Positive AEP percent is too small to express as a nonzero float fraction"
        raise ValueError(msg)
    return fraction


def aep_from_one_in_x(x: float) -> float:
    """Convert an annual 1 in X denominator to AEP percent.

    Parameters
    ----------
    x : float
        Finite denominator of at least one, including fractional values.

    Returns
    -------
    float
        Annual exceedance probability in percent, given by 100 / X.

    Raises
    ------
    ValueError
        Invalid denominator.

    Examples
    --------
    >>> aep_from_one_in_x(2)
    50.0
    """
    if _positive(x) < 1:
        msg = "Annual AEP denominator must be at least one"
        raise ValueError(msg)
    return 100 / x


def one_in_x_from_aep(aep_percent: float) -> float:
    """Convert AEP percent to the denominator of annual 1 in X.

    Parameters
    ----------
    aep_percent : float
        Annual probability in percent, greater than zero and at most 100.

    Returns
    -------
    float
        Dimensionless denominator, given by 100 divided by AEP in percent.

    Raises
    ------
    ValueError
        Invalid probability or nonfinite denominator.

    Examples
    --------
    >>> one_in_x_from_aep(0.5)
    200.0
    """
    if _positive(aep_percent) > 100:
        msg = "Annual probability cannot exceed 100%"
        raise ValueError(msg)
    return _positive(100 / aep_percent)


def aep_from_ey(ey: float) -> float:
    """Convert an expected annual count to annual exceedance probability.

    Parameters
    ----------
    ey : float
        Positive expected count per year. Fractional counts are valid.

    Returns
    -------
    float
        Probability of one or more exceedances in a year, in percent. For
        Poisson counts it is 100 (1 - exp(-EY)). Very frequent events can
        round to 100%.

    Raises
    ------
    ValueError
        Invalid exceedance rate.

    Examples
    --------
    >>> round(aep_from_ey(0.5), 4)
    39.3469
    """
    return -100 * expm1(-_positive(ey))


def ey_from_aep(aep_percent: float) -> float:
    """Recover Poisson exceedances per year from 0 < AEP (%) < 100.

    Parameters
    ----------
    aep_percent : float
        Annual probability in percent, e.g. 20 for 20%.

    Returns
    -------
    float
        -ln(1 - AEP/100). A certain event has no finite Poisson rate.

    Raises
    ------
    ValueError
        If the probability is outside (0, 100) percent or too small to
        produce a positive representable rate.

    Examples
    --------
    >>> round(ey_from_aep(20), 4)
    0.2231
    """
    if _positive(aep_percent) >= 100:
        msg = "Poisson AEP must be below 100%"
        raise ValueError(msg)
    return _positive(-log1p(-aep_percent / 100))


def aep_from_ari(ari_years: float, *, basis: Basis) -> float:
    """Map a source interval to the common annual probability axis.

    Parameters
    ----------
    ari_years : float
        Positive mean interval in years. Annual return periods must be at least one.
    basis : {'partial', 'annual'}
        Partial series assume independent Poisson exceedances at EY = 1/T.
        Annual maxima use the reciprocal probability definition.

    Returns
    -------
    float
        AEP in percent. Preserve the original interval alongside this value.

    Raises
    ------
    ValueError
        Invalid interval or unknown basis. Never infer the basis from T alone.

    Examples
    --------
    >>> round(aep_from_ari(2, basis="partial"), 4)
    39.3469
    >>> aep_from_ari(2, basis="annual")
    50.0
    """
    if basis == "partial":
        return aep_from_ey(1 / _positive(ari_years))
    if basis == "annual":
        return aep_from_one_in_x(ari_years)
    msg = "Specify partial or annual with a valid interval"
    raise ValueError(msg)


def ari_from_aep(aep_percent: float, *, basis: Basis) -> float:
    """Return the interval in years for the specified sampling convention.

    Parameters
    ----------
    aep_percent : float
        Annual probability in percent. The annual basis accepts (0, 100]
        and the partial basis requires (0, 100).
    basis : {'partial', 'annual'}
        Select reciprocal Poisson rate or reciprocal annual probability.

    Returns
    -------
    float
        Interval in years under the selected sampling convention. The
        annual result equals the annual '1 in X' denominator.

    Raises
    ------
    ValueError
        Unknown convention, nonfinite interval or invalid probability.

    Examples
    --------
    >>> round(ari_from_aep(50, basis="partial"), 4)
    1.4427
    """
    if basis == "partial":
        return _positive(1 / ey_from_aep(aep_percent))
    if basis == "annual":
        return one_in_x_from_aep(aep_percent)
    msg = "Specify partial or annual with a valid AEP"
    raise ValueError(msg)


def aep_1_in_x_from_ari(ari_years: float, *, basis: Basis) -> float:
    """Return X in annual '1 in X' notation, using the source ARI convention.

    Parameters
    ----------
    ari_years : float
        Source interval in years.
    basis : {'partial', 'annual'}
        Sampling convention as for aep_from_ari.

    Returns
    -------
    float
        Dimensionless reciprocal of the annual probability fraction.

    Raises
    ------
    ValueError
        If the interval, sampling convention or converted probability is invalid.

    Examples
    --------
    >>> round(aep_1_in_x_from_ari(2, basis="partial"), 4)
    2.5415
    """
    return one_in_x_from_aep(aep_from_ari(ari_years, basis=basis))
