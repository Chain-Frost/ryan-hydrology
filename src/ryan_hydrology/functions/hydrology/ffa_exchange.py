"""Read FFA Toolkit discharge results for comparison on an annual AEP axis."""

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal, cast, get_args

from .event_frequency import aep_fraction_to_percent
from .regional_comparison import FLOW_UNIT
from .units import convert_value

FFAPointEstimand = Literal[
    "deterministic_fitted_quantile",
    "quantile_at_expected_parameters",
    "posterior_mean_quantile",
    "posterior_median_quantile",
    "posterior_predictive_quantile",
]
_POINT_ESTIMANDS = frozenset(cast(tuple[str, ...], get_args(FFAPointEstimand)))
_FLOW_ALIASES = {"cumec": "m³/s", "cumecs": "m³/s", "l/s": "L/s"}


@dataclass(frozen=True, slots=True)
class FFAComparisonPoint:
    """A discharge quantile and its original coordinates in the source report."""

    result_number: int
    non_exceedance_fraction: float
    aep_fraction: float
    source_value: float
    source_unit: str
    flow_m3s: float

    @property
    def aep_percent(self) -> float:
        return aep_fraction_to_percent(self.aep_fraction)


@dataclass(frozen=True, slots=True)
class FFAComparison:
    """One explicitly selected point estimand from a single at-site report."""

    source_report: Path
    estimand: FFAPointEstimand
    method_id: str
    method_version: str
    package_version: str
    input_sha256: str
    settings_sha256: str
    points: tuple[FFAComparisonPoint, ...]
    status: Literal["COMPARISON_ONLY"] = field(default="COMPARISON_ONLY", init=False)


def _json_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            msg = f"Duplicate FFA report field {key!r}"
            raise ValueError(msg)
        result[key] = value
    return result


def _object(value: object, field_name: str) -> dict[str, object]:
    if not isinstance(value, dict):
        msg = f"Expected a JSON object for {field_name}"
        raise ValueError(msg)
    return cast(dict[str, object], value)


def _text(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        msg = f"Expected nonempty text for {field_name}"
        raise ValueError(msg)
    return value


def _probability(value: object, field_name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (float, int)) or not 0 < value < 1:
        msg = f"{field_name} must be a probability fraction strictly between 0 and 1"
        raise ValueError(msg)
    return value


def _point(row: dict[str, object], result_number: int) -> FFAComparisonPoint:
    f = _probability(row.get("input_non_exceedance_probability"), "Non-exceedance probability")
    aep = _probability(row.get("input_annual_exceedance_probability"), "Annual exceedance probability")
    probability = _probability(row.get("input_probability"), "Input probability")
    kind = row.get("input_probability_kind")
    if not (
        (kind == "non_exceedance" and f == probability and aep == 1.0 - probability)
        or (kind == "annual_exceedance" and aep == probability and f == 1.0 - probability)
    ):
        msg = "FFA result has inconsistent annual frequency coordinates"
        raise ValueError(msg)

    raw_value = row.get("value")
    if isinstance(raw_value, bool) or not isinstance(raw_value, (float, int)) or raw_value < 0:
        msg = "FFA result must have a finite nonnegative discharge"
        raise ValueError(msg)
    source_unit = _text(row.get("unit"), "discharge unit")
    unit = source_unit.strip()
    flow = convert_value(raw_value, _FLOW_ALIASES.get(unit, unit), FLOW_UNIT)
    return FFAComparisonPoint(result_number, f, aep, raw_value, source_unit, flow)


def read_ffa_comparison(path: Path, *, estimand: FFAPointEstimand) -> FFAComparison:
    """Read one point estimand from an installed CLI's ``results.json``.

    Source identities are carried as declared in the report. Consult the full
    FFA report and review the gauge-to-catchment relationship before comparison.
    The reader returns comparison-only data and leaves the source files intact.
    """
    if estimand not in _POINT_ESTIMANDS:
        msg = "Select a supported FFA point discharge estimand"
        raise ValueError(msg)
    report = _object(json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_json_object), "FFA report")
    if report.get("schema_version") != "ffa-analysis-report/1" or report.get("formatting_status") != "completed":
        msg = "Expected a completed ffa-analysis-report/1 result"
        raise ValueError(msg)
    if report.get("quantity", "discharge") != "discharge":
        msg = "FFA comparison requires discharge results"
        raise ValueError(msg)
    source = _object(report.get("provenance"), "FFA provenance")
    results = report.get("results")
    if not isinstance(results, list):
        msg = "Expected an FFA results array"
        raise ValueError(msg)

    points: list[FFAComparisonPoint] = []
    for number, value in enumerate(cast(list[object], results), 1):
        row = _object(value, f"result {number}")
        if row.get("meaning") == estimand:
            try:
                points.append(_point(row, number))
            except ValueError as exc:
                msg = f"Invalid FFA result {number}: {exc}"
                raise ValueError(msg) from exc
    if not points:
        msg = f"No FFA results for {estimand}"
        raise ValueError(msg)

    return FFAComparison(
        source_report=path,
        estimand=estimand,
        method_id=_text(source.get("method_id"), "method_id"),
        method_version=_text(source.get("method_version"), "method_version"),
        package_version=_text(source.get("package_version"), "package_version"),
        input_sha256=_text(source.get("input_sha256"), "input_sha256"),
        settings_sha256=_text(source.get("settings_sha256"), "settings_sha256"),
        points=tuple(points),
    )
