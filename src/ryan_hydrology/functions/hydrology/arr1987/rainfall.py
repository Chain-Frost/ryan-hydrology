"""ARR1987 Book IV §1.4.7 point rainfall requests. No design flows or method activation."""

from ..rainfall_inputs.legacy_arr87 import ARR87ContinuousEvent
from .catalogue import ARIS, METHODS, REGIONS
from .screening import Record, Review, screen


def comparison_inputs(review: Review, method_id: str, ari: int, *, fringe_reference: str = "") -> Record:
    """Screen inputs to an ARR1987 Book IV regional comparison.

    Parameters
    ----------
    review : Review
        Catchment geometry, regional and physical review, and historical
        rainfall evidence. Use the canonical units required by screen.
    method_id : str
        Nominated Book IV Index Flood Method (IFM) or Probabilistic Rational
        Method (PRM) branch identifier.
    ari : int
        Original source ARI in years, one of 2, 5, 10, 20 or 50.
    fringe_reference : str, optional
        Evidence for comparing an adjacent branch. Region differences can be
        allowed only for a declared confirmed region or reviewed crossing of
        known ARR1987 regions.

    Returns
    -------
    Record
        Screened values and all original findings, including the source and
        engineering hold. The Eastern Goldfields PRM also retains its
        unverified applicability finding.

    Raises
    ------
    ValueError
        One or more screening findings prevent using the comparison inputs.
    """
    record = screen(review, method_id, ari)
    allowed = {"METHOD_BLOCKED"}
    if method_id == "ARR1987_EASTERN_GOLDFIELDS_PRM":
        allowed.add("APPLICABILITY_UNVERIFIED")
    # Only an identified neighbouring region may differ. Unknown and
    # unreviewed locations still fail. Keep physical/sample checks intact.
    if (
        fringe_reference.strip()
        and (
            (review.region_status == "confirmed" and len(review.regions) == 1)
            or (review.region_status == "crossing" and len(set(review.regions)) > 1)
        )
        and review.region_evidence.strip()
        and all(r in REGIONS for r in review.regions)
    ):
        allowed.add("UNSUITABLE_REGION")
    errors = [f.reason for f in record.reasons if f.status not in allowed]
    if errors:
        raise ValueError(" | ".join(errors))
    return record


def rainfall_requests(
    review: Review, method_id: str, *, fringe_reference: str = ""
) -> tuple[ARR87ContinuousEvent, ...]:
    """Build the exact historical centroid requests before acquiring intensity.

    Parameters
    ----------
    review : arr1987.screening.Review
        Reviewed region, soil, vegetation, area A (km²), mainstream length L (km),
        equal-area slope S (m/km), historical chart MAR P (mm/year) and clearing
        D (%) where applicable. Use L S in metres.
    method_id : str
        Book IV branch ID. method_info gives its equation and physical criteria.
    fringe_reference : str, optional
        Boundary evidence for an adjacent comparison. All other checks remain.

    Returns
    -------
    tuple of ARR87ContinuousEvent
        One request per supported source ARI for PRM. Empty for IFM.

    Raises
    ------
    ValueError
        Unsupported event, inconsistent evidence or failed screening.

    Notes
    -----
    Book IV pp.16-19. Duration (h) is 2.31 A^0.54 in the south west,
    0.76 A^0.38 in the Wheatbelt and arid interior, and 0.56 A^0.38 in
    Pilbara and Kimberley. Do not round to a standard duration. Preflight
    cannot verify archived curve bytes.

    Examples
    --------
    >>> from ryan_hydrology.functions.hydrology.arr1987.catalogue import METHODS
    >>> from ryan_hydrology.functions.hydrology.arr1987.screening import Quantity, Review
    >>> from ryan_hydrology.functions.hydrology.arr1987.rainfall import rainfall_requests
    >>> method = METHODS["ARR1987_PILBARA_PRM"]
    >>> review = Review(
    ...     "trial", ("pilbara",), "confirmed", "region review",
    ...     method.physical_class, "confirmed", "physical review",
    ...     "geometry review", "equal_area_mainstream", "slope review",
    ...     {"area_km2": Quantity(100, "km²"), "mainstream_length_km": Quantity(20, "km"),
    ...      "eas_m_per_km": Quantity(3, "m/km"), "mar_mm": Quantity(300, "mm/year")},
    ...     "ARR1987_chart", "historical MAR review", "ARR1987",
    ...     "archived curve review", "input_checks_passed_not_engineering_approved"
    ... )
    >>> requests = rainfall_requests(review, method.identifier)
    >>> round(requests[0].duration_hours, 3), [event.ari_year for event in requests]
    (3.222, [2, 5, 10, 20, 50])
    """
    method = METHODS.get(method_id)
    if method is None or not method.source_available:
        msg = "No source recommendation for this method"
        raise ValueError(msg)
    record = comparison_inputs(review, method_id, ARIS[0], fringe_reference=fringe_reference)
    if method.family == "IFM":
        return ()
    area = record.effective_values["area_km2"]
    # Book IV pp.16-19. Distinct soil branches share duration equations.
    if method.region == "south_west":
        hours = 2.31 * area**0.54
    elif method.region in ("wheatbelt", "arid_interior"):
        hours = 0.76 * area**0.38
    elif method.region in ("pilbara", "kimberley"):
        hours = 0.56 * area**0.38
    else:
        msg = "No verified regional duration domain"
        raise ValueError(msg)
    source = f"{method_id} {method.source_locator}, A={area!r} km², {review.catchment_id}"
    return tuple(ARR87ContinuousEvent(hours, ari, source) for ari in ARIS)
