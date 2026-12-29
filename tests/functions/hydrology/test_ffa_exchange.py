"""Exercise report-field mapping independently of the optional FFA Toolkit CLI."""

import json
from pathlib import Path
from typing import cast

import pytest

from ryan_hydrology.functions.hydrology.ffa_exchange import FFAPointEstimand, read_ffa_comparison


@pytest.fixture
def results() -> list[dict[str, object]]:
    upper_limit: dict[str, object] = {
        "meaning": "quantile_monte_carlo_probability_limit",
        "value": 180,
        "unit": "m3/s",
        "reported_probability_level": 0.95,
        "probability_limit_side": "upper",
    }
    predictive: dict[str, object] = {
        "meaning": "posterior_predictive_quantile",
        "value": 90000,
        "unit": "L/s",
        "input_probability": 0.01,
        "input_probability_kind": "annual_exceedance",
        "input_non_exceedance_probability": 0.99,
        "input_annual_exceedance_probability": 0.01,
    }
    expected_parameters = {
        **predictive,
        "meaning": "quantile_at_expected_parameters",
        "value": 100,
        "unit": "cumecs",
        "input_probability": 0.99,
        "input_probability_kind": "non_exceedance",
        "input_annual_exceedance_probability": 1 - 0.99,
    }
    return [upper_limit, predictive, expected_parameters]


def report_path(tmp_path: Path, results: list[dict[str, object]], **fields: object) -> Path:
    report = {
        "schema_version": "ffa-analysis-report/1",
        "formatting_status": "completed",
        "provenance": {
            "method_id": "ln-2-bayesian",
            "method_version": "synthetic-test/1",
            "package_version": "0.1.0.dev0",
            "input_sha256": "a" * 64,
            "settings_sha256": "b" * 64,
        },
        "results": results,
        **fields,
    }
    path = tmp_path / "results.json"
    path.write_text(json.dumps(report), encoding="utf-8")
    return path


def test_reads_exact_ffa_coordinates_and_preserves_estimands(tmp_path: Path, results: list[dict[str, object]]) -> None:
    path = report_path(tmp_path, results)
    original = path.read_bytes()
    comparison = read_ffa_comparison(path, estimand="posterior_predictive_quantile")
    (point,) = comparison.points
    assert comparison.status == "COMPARISON_ONLY"
    assert comparison.source_report == path
    assert comparison.estimand == "posterior_predictive_quantile"
    assert comparison.method_id == "ln-2-bayesian"
    assert comparison.method_version == "synthetic-test/1"
    assert comparison.package_version == "0.1.0.dev0"
    assert comparison.input_sha256 == "a" * 64
    assert comparison.settings_sha256 == "b" * 64
    assert point.result_number == 2
    assert point.aep_fraction == 0.01
    assert point.aep_percent == 1.0
    assert point.non_exceedance_fraction == 0.99
    assert point.source_unit == "L/s"
    assert point.source_value == 90000
    assert point.flow_m3s == 90

    other = read_ffa_comparison(path, estimand="quantile_at_expected_parameters")
    (expected,) = other.points
    assert expected.result_number == 3
    assert expected.aep_fraction == 1 - 0.99
    assert expected.flow_m3s == 100
    assert path.read_bytes() == original


@pytest.mark.parametrize(
    ("key", "value"), [("schema_version", "other"), ("formatting_status", "failed"), ("quantity", "depth")]
)
def test_rejects_wrong_report_type(tmp_path: Path, results: list[dict[str, object]], key: str, value: str) -> None:
    with pytest.raises(ValueError, match=r"completed|discharge results"):
        read_ffa_comparison(report_path(tmp_path, results, **{key: value}), estimand="posterior_predictive_quantile")


@pytest.mark.parametrize(
    ("field_name", "value", "error"),
    [
        ("unit", "m", "Incompatible units"),
        ("unit", None, "discharge unit"),
        ("value", True, "nonnegative discharge"),
        ("value", float("nan"), "finite numeric value"),
        ("input_annual_exceedance_probability", 1, "probability fraction"),
        ("input_annual_exceedance_probability", 0.02, "inconsistent annual frequency"),
        ("input_probability_kind", "partial", "inconsistent annual frequency"),
    ],
)
def test_rejects_invalid_selected_row(
    tmp_path: Path, results: list[dict[str, object]], field_name: str, value: object, error: str
) -> None:
    results[1][field_name] = value
    with pytest.raises(ValueError, match=f"Invalid FFA result 2: .*{error}"):
        read_ffa_comparison(report_path(tmp_path, results), estimand="posterior_predictive_quantile")


def test_requires_explicit_available_point_estimand(tmp_path: Path, results: list[dict[str, object]]) -> None:
    path = report_path(tmp_path, results)
    with pytest.raises(ValueError, match="No FFA results for posterior_mean_quantile"):
        read_ffa_comparison(path, estimand="posterior_mean_quantile")
    limit = cast(FFAPointEstimand, "quantile_monte_carlo_probability_limit")
    with pytest.raises(ValueError, match="Select a supported FFA point discharge estimand"):
        read_ffa_comparison(path, estimand=limit)


def test_rejects_ambiguous_json(tmp_path: Path, results: list[dict[str, object]]) -> None:
    path = report_path(tmp_path, results)
    valid = path.read_text(encoding="utf-8")
    path.write_text('{"schema_version": "first", ' + valid[1:], encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate FFA report field 'schema_version'"):
        read_ffa_comparison(path, estimand="posterior_predictive_quantile")
