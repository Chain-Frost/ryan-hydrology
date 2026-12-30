"""Structured engineering reference derived from the calculation and screening tables."""

from dataclasses import dataclass, field
from typing import Literal

from . import flavell as f
from . import kimberley_screening as k
from . import leinster_screening as g
from . import wheatbelt_screening as w
from .arr1987 import catalogue as a
from .arr1987 import equations as eq
from .arr1987.screening import UNITS
from .event_frequency import Basis, aep_from_ari, aep_from_one_in_x
from .regional_flow import methods as p

GROUPS: dict[str, tuple[str, ...]] = {
    "flavell_pilbara": p.METHODS,
    "leinster": (g.SLOPE, g.NO_SLOPE),
    "flavell_kimberley": k.METHODS,
    "flavell_wheatbelt": (w.METHOD,),
}


@dataclass(frozen=True)
class Limit:
    field: str
    minimum: float
    maximum: float
    kind: str = "calibration range"
    events: tuple[int, ...] = ()
    exclusive_minimum: bool = False

    @property
    def unit(self) -> str:
        if self.field in UNITS:
            return UNITS[self.field]
        if self.field.endswith("_deg"):
            return "degree"
        if self.field.endswith("_mm"):
            return "mm"
        if self.field.startswith("area_sqrt"):
            return "km² √(m/km)"
        return {"length_times_eas_m": "m", "clearing_min_percent": "%"}.get(self.field, "dimensionless")

    def accepts(self, value: float) -> bool:
        return (value > self.minimum if self.exclusive_minimum else value >= self.minimum) and value <= self.maximum


VerificationLevel = Literal["V0", "V1", "V2", "V3", "V4"]
SourceRole = Literal["method", "supporting publication", "secondary", "implementation policy"]

_MRWA_URL = (
    "https://www.mainroads.wa.gov.au/technical-commercial/technical-library/"
    "road-traffic-engineering/drainage-waterways/bridge-waterways/streamflow-based-methods/"
)
_BENCHMARKS = "tests/functions/hydrology/regional_benchmarks/"


@dataclass(frozen=True)
class Reference:
    """Identify a method, factor source, or implementation convention."""

    role: SourceRole
    citation: str
    locator: str
    url: str | None = None
    sha256: str | None = None


@dataclass(frozen=True)
class Verification:
    """Record one bounded claim and the test or external evidence supporting it."""

    level: VerificationLevel
    scope: str
    test: str
    tolerance: str


@dataclass(frozen=True)
class MethodAudit:
    """Evidence for an implemented comparison, independent of any project."""

    references: tuple[Reference, ...]
    basis_evidence: str
    defaults: tuple[str, ...]
    verification: tuple[Verification, ...]


@dataclass(frozen=True)
class FrequencyAudit:
    """Keep the original ARI and reciprocal label distinct from converted AEP."""

    source_ari_years: int
    reciprocal_label_percent: float
    basis: Basis | None
    aep_percent: float | None


_ARR_PILBARA_PUBLISHED = Verification(
    "V3",
    "Rounded Book IV p.20 Example 2 index flows for 502.9 km² and 300 mm/year. "
    "Arithmetic only. The example slope of 5.37 m/km exceeds the 3.77 m/km sample bound.",
    _BENCHMARKS + "test_regional_factors.py::test_pilbara_piecewise",
    "Relative tolerance 1% accommodates the source's rounded flows.",
)
_PILBARA_CHECK = Verification(
    "V2",
    "Synthetic Flavell Pilbara 2000 and 2006 equations and rare-event factors at an area knot "
    "and at a geometric midpoint.",
    _BENCHMARKS + "test_pilbara.py::test_flavell_pilbara",
    "Relative tolerance 1e-12 accommodates power-law and logarithmic rounding on float64.",
)


def _arr_audit(m: a.Method) -> MethodAudit:
    references = [Reference("method", a.SOURCE, m.source_locator, sha256=a.SOURCE_SHA256)]
    defaults = ["Use reviewed historical rainfall and geometry. Keep the source ARI and comparison-only status."]
    test = "test_regional_series"
    if m.family == "IFM":
        references.append(
            Reference(
                "supporting publication",
                "Main Roads Western Australia, Streamflow Based Methods",
                "Table 2.1 (parallel equation), Table 2.2 (event factors)",
                _MRWA_URL,
            )
        )
        if m.region in ("pilbara", "kimberley"):
            defaults.append("Use log-log area interpolation between MRWA factor nodes, with no extrapolation.")
        elif m.physical_class in ("jarrah_laterite", "low_jarrah_sand"):
            defaults.append("Use linear clearing interpolation between MRWA factor nodes, with no extrapolation.")
    else:
        defaults.append("Use the matching historical point IFD receipt for each requested duration and ARI.")
        if m.region == "kimberley":
            references.append(
                Reference(
                    "secondary",
                    "Thunderbird Mineral Sands Project Baseline Surface Hydrology Study",
                    "Appendix 1, PDF p.37, Rational Method Frequency Factors. Confirm against Book IV p.19.",
                    "https://mbsenvironmental.com.au/wp-content/uploads/2023/10/"
                    "A5-Mine-Site-Development-Envelope-Surface-Hydrology-Study.pdf#page=37",
                )
            )
            defaults.append("Use log-log mainstream-length interpolation for runoff ratios, with no extrapolation.")
        elif m.physical_class in ("jarrah_laterite", "low_jarrah_sand"):
            defaults.append("Use linear clearing interpolation for verified ratios. Refuse missing factor nodes.")
        if m.identifier == "ARR1987_EASTERN_GOLDFIELDS_PRM":
            test = "test_arid_legacy_comparison"
    verification = (
        Verification(
            "V2",
            "Synthetic source-event flows compared with independent JavaScript log-sum targets.",
            _BENCHMARKS + f"test_regional_factors.py::{test}",
            "Absolute tolerance 5.1e-11 m³/s covers ten-decimal target rounding.",
        ),
    )
    if m.identifier == "ARR1987_PILBARA_IFM":
        verification += (_ARR_PILBARA_PUBLISHED,)
    return MethodAudit(
        tuple(references),
        "Unresolved for the supplied historical source. Preserve the ARI; leave converted AEP empty.",
        tuple(defaults),
        verification,
    )


def _flavell_audit(method: str, locator: str) -> MethodAudit:
    references = [Reference("method", p.SOURCE, locator, "https://doi.org/10.7158/W11-865.2012.16.1")]
    if method in p.METHODS:
        defaults = (
            "Sample extrapolation defaults to False. Factor extrapolation is unavailable.",
            "Use log-log area interpolation between the published factor nodes.",
        )
        check = _PILBARA_CHECK
        if method == p.METHODS[1]:
            references.append(
                Reference("implementation policy", "Ryan Hydrology", "2000 sample limits as a conservative 2006 proxy")
            )
    elif method in (g.SLOPE, g.NO_SLOPE):
        defaults = ("Select the slope or documented no-slope branch explicitly. There is no automatic fallback.",)
        check = Verification(
            "V2",
            "Independent equation evaluation for both branches and synthetic shape cases.",
            _BENCHMARKS + "test_flavell.py::test_leinster",
            "Absolute tolerance 5.01e-11 m³/s covers ten-decimal target rounding.",
        )
    elif method in k.METHODS:
        defaults = ("Select the area, slope or paired maximum explicitly. No automatic branch fallback.",)
        check = Verification(
            "V2",
            "Synthetic independently evaluated area, slope and paired maximum at all source events.",
            _BENCHMARKS + "test_flavell.py::test_kimberley",
            "Absolute tolerance 5.1e-10 m³/s covers nine-decimal target rounding.",
        )
    else:
        defaults = (
            "At an exact Table 7 node use the source factor. Between nodes choose semi-log or log-log explicitly.",
            "Use Q20 for the 50- and 100-year growth estimates.",
        )
        check = Verification(
            "V2",
            "Synthetic independently evaluated direct flows, table nodes and both off-node choices.",
            _BENCHMARKS + "test_flavell.py::test_wheatbelt",
            "Absolute tolerance 5.1e-10 m³/s covers nine-decimal target rounding.",
        )
    return MethodAudit(
        tuple(references),
        "Existing comparison convention treats source ARIs as partial-series and applies a Poisson conversion.",
        defaults,
        (check,),
    )


@dataclass(frozen=True)
class MethodInfo:
    identifier: str
    region: str
    family: str
    source: str
    aris: tuple[int, ...]
    requirements: str
    bounds: tuple[Limit, ...]
    basis: Basis | None
    caution: str
    audit: MethodAudit | None = field(default=None, kw_only=True, compare=False, repr=False)

    @property
    def frequencies(self) -> tuple[FrequencyAudit, ...]:
        """Return original event labels and conversion under the declared basis."""
        return tuple(
            FrequencyAudit(
                ari,
                aep_from_one_in_x(ari),
                self.basis,
                aep_from_ari(ari, basis=self.basis) if self.basis is not None else None,
            )
            for ari in self.aris
        )


def _arr(m: a.Method) -> MethodInfo:
    seen: set[str] = set()
    limits: list[Limit] = []
    for b in m.sample:
        limits.append(Limit(b.field, b.minimum, b.maximum, "factor table" if b.field in seen else "calibration range"))
        seen.add(b.field)
    if m.lower_clearing_exclusive is not None:
        limits.append(Limit("clearing_percent", m.lower_clearing_exclusive, 100, "physical restriction", (), True))
    if m.physical_class in ("jarrah_laterite", "low_jarrah_sand"):
        nodes = eq.C_JARRAH if m.family == "PRM" else eq.JARRAH
        limits.append(
            Limit(
                "clearing_percent",
                nodes[0][0],
                nodes[-1][0],
                "verified factor table",
                tuple(y for y in a.ARIS if y != 10) if m.family == "PRM" else (),
            )
        )
    if m.physical_class == "mitchell_plateau":
        limits.append(Limit("mainstream_length_km", eq.C_KIMBERLEY[0][0], eq.C_KIMBERLEY[-1][0], "factor table"))
    required = m.physical_class + ", reviewed area, mainstream length, equal-area slope and historical MAR"
    if "clearing_percent" in seen:
        required += ", clearing"
    if m.family == "PRM":
        required += ", historical point IFD (ARR1987 centroid curves)"
    return MethodInfo(
        m.identifier,
        m.region,
        m.family,
        a.SOURCE + " " + m.source_locator,
        a.ARIS,
        required,
        tuple(limits),
        None,
        m.hold,
        audit=_arr_audit(m),
    )


def method_info(method: str) -> MethodInfo:
    """Look up one implemented ID without site data.

    Parameters
    ----------
    method : str
        Exact identifier from method_catalogue().

    Returns
    -------
    MethodInfo
        Source, original events, physical requirements, bounds and caveats.
        A missing basis requires explicit evidence before plotting.

    Raises
    ------
    ValueError
        Unknown or unavailable equation.

    Examples
    --------
    >>> method_info("ARR1987_PILBARA_IFM").aris
    (2, 5, 10, 20, 50)
    """
    if method in a.METHODS and a.METHODS[method].source_available:
        return _arr(a.METHODS[method])
    region = next((name for name, ids in GROUPS.items() if method in ids), None)
    if region is None:
        msg = f"Unknown calculation ID: {method}"
        raise ValueError(msg)
    caution = "Comparison only. Independent validation outstanding."
    limits: list[Limit] = []
    if method in p.METHODS:
        original = method == p.METHODS[0]
        locator = "eqs 1-7, Table 3" if original else "eqs 8-13, Table 4"
        required = "typical Pilbara, reviewed profile and centroid, area and equal-area slope"
        if original:
            required += ", mainstream length"
        else:
            caution = "Conservative 2000 proxy. Independent 2006 limits unverified."
        limits = [
            Limit(key, *pair, "calibration range" if original else "proxy range")
            for key, pair in p.SAMPLE.items()
            if original or key not in ("mainstream_length_km", "shape_raw")
        ]
        limits.extend(Limit(key, *pair, "optional screening") for key, pair in p.SUPPLEMENTARY.items())
        limits.append(Limit("area_km2", p.AREAS[0], p.AREAS[-1], "factor table", (50, 100)))
    elif method in (g.SLOPE, g.NO_SLOPE):
        slope = method == g.SLOPE
        locator = "§7 Table 11, eqs " + ("32-37" if slope else "38-43")
        required = "representative incised channel, area, mainstream length and " + (
            "equal-area slope evidence" if slope else "documented absence of slope"
        )
        limits = [
            Limit(key, *pair) for key, pair in g.SAMPLE.items() if slope or key not in ("eas_m_per_km", "area_sqrt_eas")
        ]
    elif method in k.METHODS:
        locator = {k.AREA: "eqs 14-19", k.SLOPE: "eqs 20-25", k.MAXIMUM: "eqs 14-25, paired maximum"}[method]
        required = "rugged inland, geometry, centroid, equal-area slope and historical point R24"
        if method == k.SLOPE:
            required += " for ARI ≥10 only"
        limits = [Limit(key, *pair, "provisional screening") for key, pair in f.K_BOUNDS.items()]
        caution = k.CALIBRATION_HOLD
    else:
        locator = "eqs 26-31, Table 7"
        required = "cleared agricultural loam, comparable history and storage, reviewed geometry, historical R12 and 50-year R12/R24"
        limits = [Limit(key, lo, hi) for key, _, lo, hi in w.GEOMETRY]
        limits.extend(Limit(key, *pair) for key, pair in w.DERIVED.items())
        limits.extend(Limit(f"rain_{duration}min_50ari_mm", *pair) for duration, pair in w.RAIN_LIMITS.items())
        limits.append(Limit("clearing_min_percent", w.MIN_CLEARING, 100, "physical restriction"))
        limits.append(Limit("area_km2", f.AREAS[0], f.AREAS[-1], "verified factor table", (50, 100)))
        caution = "Off-node Table 7 interpolation is a sensitivity choice."
    return MethodInfo(
        method,
        region,
        "Flavell",
        p.SOURCE + " " + locator,
        p.ARIS,
        required,
        tuple(limits),
        "partial",
        caution,
        audit=_flavell_audit(method, locator),
    )


def method_bounds(method: str) -> tuple[Limit, ...]:
    """Return numerical screens. Empty events means every supported ARI. Empty bounds mean no verified envelope."""
    return method_info(method).bounds


def method_requirements(method: str) -> str:
    """Return physical and input evidence required for one calculation ID."""
    return method_info(method).requirements
