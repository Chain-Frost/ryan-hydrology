"""Regression tests for trafficability decisions and hydraulic input provenance."""

from math import inf, nextafter
from pathlib import Path

import pytest

from ryan_hydrology.functions.hydrology.closure_adapters import read_hydraulic_csv
from ryan_hydrology.functions.hydrology.closure_intervals import ClosureInterval, IntervalMethod
from ryan_hydrology.functions.hydrology.roadway_closure import (
    EventIdentity,
    HydraulicSeries,
    InputUnit,
    TrafficabilityPolicy,
    assess_trafficability,
)


@pytest.mark.parametrize(
    ("policy", "peak", "units", "expected_hours"),
    [
        (TrafficabilityPolicy("discharge", 5, "signed"), -10, "m³/s", 0),
        (TrafficabilityPolicy("discharge", 5, "magnitude", magnitude=True), 10, "m³/s", 1),
        (TrafficabilityPolicy("depth", 0.5, "depth"), 1, "m", 1),
        (TrafficabilityPolicy("velocity", 1, "velocity", magnitude=True), 2, "m/s", 1),
        (TrafficabilityPolicy("depth_velocity", 1, "product", magnitude=True), 2, "m²/s", 1),
    ],
)
def test_trafficability_policies(policy: TrafficabilityPolicy, peak: float, units: str, expected_hours: float) -> None:
    series = HydraulicSeries(
        EventIdentity("fixture", "Road"), (0, 1, 2), discharge=(0, -10, 0), depth=(0, 1, 0), velocity=(0, -2, 0)
    )

    assessment = assess_trafficability(series, policy, max_gap_hours=1)

    assert assessment.criterion_values == (0, peak, 0)
    assert assessment.units == units
    assert assessment.result.total_hours == expected_hours


def test_declared_units_match_canonical_series_with_source_provenance(tmp_path: Path) -> None:
    path = tmp_path / "declared.csv"
    path.write_text("t,Q,H,V\n0,0,0,0\n3600,10000,100,7.2\n7200,0,0,0\n", encoding="utf-8")
    identity = EventIdentity("", "Road", "Existing", "01p", "0060m", "TP01")
    series = read_hydraulic_csv(
        path,
        identity,
        time_column="t",
        time_unit="second",
        columns={"discharge": "Q", "depth": "H", "velocity": "V"},
        column_units={"Q": "L/s", "H": "cm", "V": "km/h"},
    )
    expected_identity = EventIdentity(str(path), "Road", "Existing", "01p", "0060m", "TP01", str(tmp_path))
    canonical_series = HydraulicSeries(expected_identity, (0, 1, 2), (0, 10, 0), (0, 1, 0), (0, 2, 0))
    assert series.identity == canonical_series.identity
    assert series.times_hours == canonical_series.times_hours
    assert series.discharge == canonical_series.discharge
    assert series.depth == canonical_series.depth
    assert series.velocity == canonical_series.velocity
    assert series.input_units == (
        InputUnit("t", "second", "h", 1 / 3600),
        InputUnit("Q", "L/s", "m³/s", 0.001),
        InputUnit("H", "cm", "m", 0.01),
        InputUnit("V", "km/h", "m/s", 5 / 18),
    )

    policy = TrafficabilityPolicy("depth_velocity", 1, "Product threshold")
    converted = assess_trafficability(series, policy, max_gap_hours=1)
    canonical = assess_trafficability(canonical_series, policy, max_gap_hours=1)

    assert converted.criterion_values == canonical.criterion_values == (0, 2, 0)
    assert converted.closed == canonical.closed == (False, True, False)
    assert converted.result == canonical.result
    assert converted.result.intervals == (ClosureInterval(0.5, 1.5, False, False),)
    assert converted.input_units == series.input_units


def test_no_data_markers_apply_before_unit_conversion(tmp_path: Path) -> None:
    path = tmp_path / "depth.csv"
    path.write_text("t,H\n0,0\n1,999\n", encoding="utf-8")
    identity = EventIdentity("", "Road")

    with pytest.raises(ValueError, match=r"line 3.*no-data"):
        read_hydraulic_csv(
            path,
            identity,
            time_column="t",
            time_unit="h",
            columns={"depth": "H"},
            column_units={"H": "cm"},
            no_data_values=(999,),
        )

    series = read_hydraulic_csv(
        path,
        identity,
        time_column="t",
        time_unit="h",
        columns={"depth": "H"},
        column_units={"H": "cm"},
        no_data_values=(9.99,),
    )
    assert series.depth == pytest.approx((0.0, 9.99))


@pytest.mark.parametrize(("method", "start_hour"), [("linear", 1.0), ("previous", 2.0)])
def test_exact_threshold_is_open(method: IntervalMethod, start_hour: float) -> None:
    threshold = 1.0
    values = (nextafter(threshold, 0.0), threshold, nextafter(threshold, inf), threshold)
    series = HydraulicSeries(EventIdentity("fixture", "Road"), (0, 1, 2, 3), depth=values)

    assessment = assess_trafficability(
        series, TrafficabilityPolicy("depth", threshold, "Depth threshold"), max_gap_hours=1, method=method
    )

    assert assessment.threshold == threshold
    assert assessment.closed == (False, False, True, False)
    assert assessment.result.intervals == (ClosureInterval(start_hour, 3.0, False, False),)
    assert assessment.result.total_hours == 3.0 - start_hour
