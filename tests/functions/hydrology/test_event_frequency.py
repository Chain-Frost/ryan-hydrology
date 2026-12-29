"""Published frequent-event checks and native RFFE convention regression tests."""

import math

import pytest

from ryan_hydrology.functions.hydrology import event_frequency as freq
from ryan_hydrology.functions.hydrology.rffe import parse_response, rffe_2016_aep_percent


@pytest.mark.parametrize(("x", "percent"), [(2, 50), (5, 20), (10, 10), (20, 5), (50, 2), (100, 1)])
def test_rffe_denominators(x: int, percent: int) -> None:
    assert rffe_2016_aep_percent(x) == percent
    assert freq.aep_from_one_in_x(x) == percent
    assert freq.one_in_x_from_aep(percent) == x
    assert freq.aep_from_ari(x, basis="annual") == percent
    assert freq.ari_from_aep(percent, basis="annual") == x
    assert freq.aep_fraction_to_percent(1 / x) == percent
    assert freq.aep_percent_to_fraction(percent) == 1 / x


def test_native_schema_is_preserved() -> None:
    results, _ = parse_response('results = [{"aep":2,"flow":10},{"aep":100,"flow":75}];')
    review = results.assign(aep_percent=results["aep"].map(rffe_2016_aep_percent))
    assert results.columns.tolist() == ["aep", "flow"]
    assert review.to_dict("records") == [
        {"aep": 2, "flow": 10, "aep_percent": 50.0},
        {"aep": 100, "flow": 75, "aep_percent": 1.0},
    ]


@pytest.mark.parametrize(("years", "percent"), [(0.5, 86.47), (2, 39.35), (5, 18.13)])
def test_bom_published_rounded_values(years: float, percent: float) -> None:
    # BoM Design Rainfalls probability terminology table, AEP rounded to two decimals.
    assert freq.aep_from_ari(years, basis="partial") == pytest.approx(percent, abs=0.005)
    assert freq.aep_from_ey(1 / years) == pytest.approx(percent, abs=0.005)
    aep = freq.aep_from_ari(years, basis="partial")
    assert freq.aep_fraction_to_percent(freq.aep_percent_to_fraction(aep)) == pytest.approx(aep, rel=1e-15)


@pytest.mark.parametrize(("fraction", "percent"), [(0, 0), (0.001, 0.1), (0.005, 0.5), (1, 100)])
def test_convert_aep_representations(fraction: float, percent: float) -> None:
    assert freq.aep_fraction_to_percent(fraction) == percent
    assert freq.aep_percent_to_fraction(percent) == fraction


@pytest.mark.parametrize("value", [True, False, -0.01, 101, math.nan, math.inf, -math.inf, 10**400])
def test_invalid_aep_representations(value: float) -> None:
    with pytest.raises(ValueError, match="AEP fraction"):
        freq.aep_fraction_to_percent(value)
    with pytest.raises(ValueError, match="AEP percent"):
        freq.aep_percent_to_fraction(value)


def test_aep_representations_require_explicit_scale() -> None:
    assert freq.aep_percent_to_fraction(0.01) == 0.0001
    with pytest.raises(ValueError, match="AEP fraction"):
        freq.aep_fraction_to_percent(2)
    with pytest.raises(ValueError, match="too small"):
        freq.aep_percent_to_fraction(math.ulp(0.0))


def test_inverse_and_endpoints() -> None:
    assert freq.aep_from_one_in_x(1) == 100
    assert freq.one_in_x_from_aep(100) == 1
    assert freq.aep_from_one_in_x(2.5) == 40
    assert freq.aep_from_one_in_x(200) == 0.5
    assert freq.ey_from_aep(50) == pytest.approx(math.log(2))
    assert freq.ari_from_aep(50, basis="partial") == pytest.approx(1 / math.log(2))
    assert freq.aep_1_in_x_from_ari(2, basis="partial") == pytest.approx(2.54149408254)
    assert freq.aep_from_ey(freq.ey_from_aep(1e-16)) == pytest.approx(1e-16, rel=1e-12, abs=0)
    with pytest.raises(ValueError):
        freq.ey_from_aep(100)
    with pytest.raises(ValueError):
        freq.one_in_x_from_aep(100.1)
    with pytest.raises(ValueError):
        freq.aep_from_one_in_x(0.99)
    with pytest.raises(ValueError):
        rffe_2016_aep_percent(200)


@pytest.mark.parametrize("value", [True, 0, -1, math.nan, math.inf])
def test_invalid(value: float) -> None:
    for convert in (
        freq.aep_from_one_in_x,
        freq.one_in_x_from_aep,
        freq.aep_from_ey,
        freq.ey_from_aep,
        rffe_2016_aep_percent,
    ):
        with pytest.raises(ValueError):
            convert(value)
