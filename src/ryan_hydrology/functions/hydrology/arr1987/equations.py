"""Evaluate screened WA ARR1987 Book IV §1.4.7 methods for comparison."""

from pathlib import Path

from ..rainfall_inputs import Location
from ..rainfall_inputs.legacy_arr87 import ARR87ContinuousResult, qualify_arr87_continuous_curves
from ..regional_comparison import Comparison, Factor, Interpolation, fringe_warning, interpolate
from .catalogue import ARIS, METHODS, SOURCE
from .rainfall import comparison_inputs, rainfall_requests
from .screening import Record, Review

# MRWA Streamflow Based Methods Tables 2.1-2.2. ARI order 2,5,10,20,50 years.
PILBARA = (
    (1.0, (0.55, 1.0, 1.58, 2.40, 3.90)),
    (10.0, (0.52, 1.0, 1.70, 2.77, 4.90)),
    (100.0, (0.50, 1.0, 1.81, 3.20, 6.30)),
    (1000.0, (0.48, 1.0, 1.94, 3.70, 7.90)),
    (10000.0, (0.46, 1.0, 2.08, 4.25, 9.90)),
)
KIMBERLEY = (
    (1.0, (1.0, 1.37, 1.63, 1.90, 2.25)),
    (10.0, (1.0, 1.47, 1.87, 2.31, 2.95)),
    (100.0, (1.0, 1.58, 2.15, 2.85, 3.88)),
    (1000.0, (1.0, 1.69, 2.47, 3.50, 5.20)),
    (10000.0, (1.0, 1.81, 2.84, 4.27, 6.85)),
)
JARRAH = (
    (0.0, (1.0, 1.60, 2.20, 3.0, 4.25)),
    (50.0, (1.0, 1.45, 1.85, 2.30, 3.00)),
    (100.0, (1.0, 1.28, 1.50, 1.75, 2.05)),
)
# PRM, Book IV p.16 example and p.19 length factors (secondary comparison,
# Thunderbird surface hydrology study, calculation sheet). Never use ARI 100.
C_JARRAH = ((50.0, (0.75, 0.88, 1.0, 1.13, 1.27)), (100.0, (0.81, 0.91, 1.0, 1.10, 1.21)))
C_KIMBERLEY = (
    (1.0, (0.85, 0.92, 1.0, 1.09, 1.20)),
    (10.0, (0.72, 0.86, 1.0, 1.14, 1.31)),
    (100.0, (0.61, 0.80, 1.0, 1.22, 1.48)),
    (250.0, (0.57, 0.78, 1.0, 1.25, 1.63)),
)


def _lookup(
    table: tuple[tuple[float, tuple[float, ...]], ...],
    x: float,
    j: int,
    mode: Interpolation = "log-log",
    *,
    axis_unit: str,
) -> Factor:
    return interpolate(tuple((node, row[j]) for node, row in table), x, mode, axis_unit=axis_unit)


def _fixed(value: float) -> Factor:
    return Factor(value, 0.0, 0.0, value, value, 0.0, "constant")


def _checked(review: Review, method: str, ari: int, family: str, fringe_reference: str) -> Record:
    item = METHODS.get(method)
    if item is None or item.family != family:
        msg = "Require a matching ARR1987 catalogue identifier"
        raise ValueError(msg)
    return comparison_inputs(review, method, ari, fringe_reference=fringe_reference)


def _references(review: Review) -> tuple[str, ...]:
    return (
        review.geometry_source,
        review.slope_source,
        review.region_evidence,
        review.physical_evidence,
        review.mar_source,
    )


def _index_factors(method: str, d: dict[str, float], ari: int) -> tuple[int, float, Factor]:
    a, p = d["area_km2"], d["mar_mm"]
    j = ARIS.index(ari)
    ref = 2
    match METHODS[method].physical_class:
        case "jarrah_laterite" | "low_jarrah_sand":
            cl = d["clearing_percent"]
            index = 8.22e-9 * a**0.73 * p**2.22 * d["length_times_eas_m"] ** 0.28 * 10 ** (0.0064 * cl)
            factor = _lookup(JARRAH, cl, j, "linear", axis_unit="%")
        case "karri_loam" if method == "ARR1987_SW_KARRI_LOAM_IFM":
            index = 6.01e-9 * a**0.87 * p**2.41
            factor = _fixed((1.0, 1.51, 1.94, 2.40, 3.05)[j])
        case "karri_loam" | "jarrah_loam":
            index = 3.68e-8 * a**0.68 * p**2.29 * 10 ** (0.0081 * d["clearing_percent"])
            factor = _fixed((1.0, 1.75, 2.55, 3.50, 5.10)[j])
        case "loam" if method == "ARR1987_PILBARA_IFM":
            ref = 5
            index = 0.000673 * a**0.72 * p**1.51
            factor = _lookup(PILBARA, a, j, axis_unit="km²")
        case "loam" if method == "ARR1987_WB_LOAM_CLEARED_IFM":
            ref = 5
            index = 2.77e-6 * a**0.52 * p**2.12
            factor = _fixed((0.48, 1.0, 1.84, 3.23, 6.10)[j])
        case "loam_or_laterite" | "sand" | "albany_sand":
            ref = 5
            index = 0.304 * a**0.60 * 10 ** (0.0052 * d["clearing_percent"])
            factor = _fixed((0.50, 1.0, 1.76, 3.05, 5.65)[j])
        case "mixed_sand_loam_rock":
            index = 9.34 * a**0.56
            factor = _lookup(KIMBERLEY, a, j, axis_unit="km²")
        case _:
            msg = "Unsupported index equation"
            raise ValueError(msg)
    return ref, index, factor


def index_flood(review: Review, method: str, ari: int, *, fringe_reference: str = "") -> Comparison:
    """Estimate a WA ARR1987 index flood at the nominated source ARI.

    Parameters
    ----------
    review : arr1987.screening.Review
        Reviewed region, soil, vegetation, area A (km²), mainstream length L (km),
        equal-area slope S (m/km), historical chart MAR P (mm/year) and clearing
        D (%) where applicable. Use L S in metres.
    method : str
        Book IV IFM branch identifier. The catalogue describes its physical
        criteria and calibration sample bounds.
    ari : int
        Original source recurrence interval in years, one of 2, 5, 10, 20 or 50.
    fringe_reference : str, optional
        Boundary evidence for an adjacent comparison. All other checks remain.

    Returns
    -------
    Comparison
        Peak discharge in m³/s with the original ARI, reference index and event
        factor, effective inputs, supporting references and warnings.
        Use for comparison at the source event only.

    Raises
    ------
    ValueError
        Unsupported event, inconsistent evidence or failed screening.

    Notes
    -----
    Multiply the regional index by a dimensionless event factor. The
    5-year peak anchors Pilbara, Wheatbelt and Albany. The 2-year peak anchors
    the other implemented branches. Interpolate clearing linearly and area in log-log
    space (MRWA Tables 2.1-2.2). P is screened even when absent from the
    regression. No event IFD is used.
    Review the catalogue bounds and independent applicability evidence before
    use. The event axis is discrete and retains its original ARI convention.

    References
    ----------
    Australian Rainfall and Runoff (1987), Vol. 1, Book IV, §1.4.7
    (supplied excerpt, printing unconfirmed). Main Roads Western Australia,
    Streamflow Based Methods, Tables 2.1 and 2.2.

    Examples
    --------
    A synthetic Pilbara loam site at the 100 km² table knot has a 20-year
    factor of 3.20.

    >>> from ryan_hydrology.functions.hydrology.arr1987.screening import Quantity
    >>> quantities = {
    ...     "area_km2": Quantity(100, "km²"),
    ...     "mainstream_length_km": Quantity(20, "km"),
    ...     "eas_m_per_km": Quantity(3, "m/km"),
    ...     "mar_mm": Quantity(300, "mm/year"),
    ... }
    >>> review = Review(
    ...     "SYNTHETIC", ("pilbara",), "confirmed", "example map", "loam",
    ...     "confirmed", "example soil", "example geometry",
    ...     "equal_area_mainstream", "example profile", quantities,
    ...     "ARR1987_chart", "example chart", "", "", "",
    ... )
    >>> result = index_flood(review, "ARR1987_PILBARA_IFM", 20)
    >>> round(result.flow_m3s, 1)
    326.3
    """
    record = _checked(review, method, ari, "IFM", fringe_reference)
    d = record.effective_values.copy()
    ref, index, factor = _index_factors(method, d, ari)
    d.update(index_ari_years=ref, index_flow_m3s=index)
    return Comparison(
        review.catchment_id,
        method,
        ari,
        SOURCE + " " + record.source_locator,
        index * factor.value,
        tuple(d.items()),
        _references(review),
        factor,
        warnings=fringe_warning(fringe_reference),
    )


def _runoff(method: str, d: dict[str, float], j: int) -> tuple[int, float, Factor]:  # noqa: C901 - retain the benchmarked validation and calculation order
    length = d["mainstream_length_km"]
    match METHODS[method].physical_class:
        case "jarrah_laterite" | "low_jarrah_sand":
            cl = d["clearing_percent"]
            c = 0.0312 * 10 ** (0.0043 * cl) * d["length_times_eas_m"] ** 0.24
            if j == 2:
                return 10, c, _fixed(1.0)
            if cl < C_JARRAH[0][0]:
                msg = "Unverified zero-clearing C ratio row"
                raise ValueError(msg)
            return 10, c, _lookup(C_JARRAH, cl, j, "linear", axis_unit="%")
        case "karri_loam" if method == "ARR1987_SW_KARRI_LOAM_PRM":
            return 10, 0.0656 * d["area_km2"] ** 0.22, _fixed((0.79, 0.91, 1.0, 1.08, 1.16)[j])
        case "karri_loam" | "jarrah_loam":
            return 10, 0.215 * 10 ** (0.0073 * d["clearing_percent"]), _fixed((0.57, 0.80, 1.0, 1.20, 1.42)[j])
        case "loam" if method == "ARR1987_PILBARA_PRM":
            return 2, 0.307 * length**-0.20, _fixed((1.0, 1.46, 2.21, 3.60, 5.20)[j])
        case "eastern_goldfields":
            return 10, 0.346 * length**-0.42, _fixed((0.34, 0.70, 1.0, 1.28, 1.62)[j])
        case "loam" if method == "ARR1987_WB_LOAM_CLEARED_PRM":
            return 10, 0.346 * length**-0.42, _fixed((0.41, 0.65, 1.0, 1.54, 2.20)[j])
        case "loam_or_laterite" | "sand" | "albany_sand":
            return (
                10,
                0.106 * length**-0.32 * 10 ** (0.0042 * d["clearing_percent"]),
                _fixed((0.43, 0.67, 1.0, 1.45, 1.98)[j]),
            )
        case "mixed_sand_loam_rock" | "mitchell_plateau":
            return 10, 0.77 * length**-0.23, _lookup(C_KIMBERLEY, length, j, axis_unit="km")
        case _:
            msg = "Unsupported runoff equation"
            raise ValueError(msg)


def rational(
    review: Review,
    method: str,
    ari: int,
    *,
    rainfall: ARR87ContinuousResult,
    centroid: Location,
    raw_path: Path,
    fringe_reference: str = "",
) -> Comparison:
    """Calculate a historical WA Probabilistic Rational Method comparison.

    Parameters
    ----------
    review : arr1987.screening.Review
        Reviewed region, soil, vegetation, area A (km²), mainstream length L (km),
        equal-area slope S (m/km), historical chart MAR P (mm/year) and clearing
        D (%) where applicable. Use L S in metres.
    method : str
        Book IV PRM branch identifier. The catalogue describes its physical
        criteria and calibration sample bounds.
    ari : int
        Original source recurrence interval in years, one of 2, 5, 10, 20 or 50.
    rainfall : ARR87ContinuousResult
        Qualified ARR1987 centroid curves with the exact method, catchment,
        ARI and continuous duration required by `rainfall_requests`.
    centroid : Location
        Exact request point, including datum.
    raw_path : Path
        Archived provider response for receipt verification.
    fringe_reference : str, optional
        Boundary evidence for an adjacent comparison. All other checks remain.

    Returns
    -------
    Comparison
        Peak discharge in m³/s with the original ARI, runoff coefficients,
        event factor, duration in hours, intensity in mm/h, and rainfall
        and catchment provenance. Use for comparison at the source event only.

    Raises
    ------
    ValueError
        Unsupported event, inconsistent evidence or failed screening.
    OSError
        Archived rainfall evidence cannot be read.

    Notes
    -----
    Book IV equation 1.1 gives Q = 0.278 A C I. Multiply the dimensionless
    reference runoff coefficient by its event ratio. Pilbara uses the 2-year
    reference and the other branches use the 10-year reference.
    Clearing ratios interpolate linearly, length ratios log-log. Unverified
    Jarrah ratios are blocked. Eastern Goldfields has one calibration site.
    Use the exact `rainfall_requests` duration and historical point intensity
    in mm/h. The equation uses the unadjusted point intensity and uncapped
    event coefficient. The event axis retains the original ARI convention.
    Review catalogue bounds and independent applicability evidence before use.

    References
    ----------
    Australian Rainfall and Runoff (1987), Vol. 1, Book IV, §1.4.7 and
    equation 1.1 (supplied excerpt, printing unconfirmed). The Kimberley
    and Mitchell Plateau coefficient ratios use a secondary calculation
    sheet from the Thunderbird surface hydrology study. Verify them against
    Book IV p. 19.

    Examples
    --------
    For the 2-year Pilbara branch at L = 20 km, A = 100 km² and a
    hypothetical verified intensity of 12 mm/h, the reference coefficient
    is also the event coefficient. Applying equation 1.1 gives m³/s.

    >>> coefficient = 0.307 * 20**-0.20
    >>> round(0.278 * 100 * coefficient * 12, 3)
    56.255
    """
    record = _checked(review, method, ari, "PRM", fringe_reference)
    if rainfall.reference_only or centroid.role != "centroid" or rainfall.requested != centroid:
        msg = "Require matching historical centroid rainfall"
        raise ValueError(msg)
    event = rainfall_requests(review, method, fringe_reference=fringe_reference)[ARIS.index(ari)]
    rows = [row for row in rainfall.rows if row.event.ari_year == ari]
    if len(rows) != 1 or rows[0].event != event:
        msg = "Require one exact method, catchment, duration and event match"
        raise ValueError(msg)
    verified = qualify_arr87_continuous_curves(
        rainfall.curves,
        rainfall.receipt,
        raw_path,
        requested=centroid,
        events=[event],
        required_provider_version=rainfall.receipt.provider_version,
        as_of=rainfall.as_of,
        max_age_days=rainfall.max_age_days,
    )
    intensity = verified.rows[0].intensity_mm_per_hour
    if intensity != rows[0].intensity_mm_per_hour:
        msg = "Stored intensity disagrees with historical curve"
        raise ValueError(msg)
    d = record.effective_values.copy()
    ref, c, factor = _runoff(method, d, ARIS.index(ari))
    cy = c * factor.value
    d.update(
        reference_ari_years=ref,
        reference_coefficient=c,
        event_coefficient=cy,
        duration_hours=event.duration_hours,
        intensity_mm_per_hour=intensity,
        latitude_deg=centroid.latitude,
        longitude_deg=centroid.longitude,
    )
    refs = (
        *_references(review),
        review.ifd_source,
        centroid.crs,
        rainfall.receipt.provider_version,
        rainfall.receipt.raw_sha256,
    )
    return Comparison(
        review.catchment_id,
        method,
        ari,
        SOURCE + " " + record.source_locator,
        0.278 * d["area_km2"] * cy * intensity,
        tuple(d.items()),
        refs,
        factor,
        warnings=fringe_warning(fringe_reference)
        + tuple(f.reason for f in record.reasons if f.status == "APPLICABILITY_UNVERIFIED")
        + (
            ("Kimberley C ratios based on a secondary calculation sheet. Verify against Book IV p.19.",)
            if method in ("ARR1987_KIMBERLEY_PRM", "ARR1987_MITCHELL_PLATEAU_PRM")
            else ()
        ),
    )


def equation_sources() -> tuple[str, str]:
    """Return executable branch definitions for the generated reference.

    Returns
    -------
    tuple of str
        Python source text of the index-flood branches followed by the
        probabilistic rational runoff-coefficient branches.

    Raises
    ------
    OSError
        Installed Python source is unavailable for inspection.
    """
    from inspect import getsource

    return getsource(_index_factors).strip(), getsource(_runoff).strip()
