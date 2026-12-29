"""Explicit unit conversions and published-equation input contracts."""

from math import nextafter
from typing import cast

import pytest

from ryan_hydrology.functions.hydrology import kimberley_screening as kimberley
from ryan_hydrology.functions.hydrology import wheatbelt_screening as wheatbelt
from ryan_hydrology.functions.hydrology.arr1987 import screening as arr1987
from ryan_hydrology.functions.hydrology.units import Quantity, convert_value


@pytest.mark.parametrize(
    ("value", "source", "target", "expected"),
    [
        (10_000, "m2", "ha", 1),
        (10_000, "ha", "km²", 100),
        (20_000, "m", "km", 20),
        (1, "%", "m/km", 10),
        (0.003, "m/m", "m/km", 3),
        (0.75, "fraction", "%", 75),
        (30, "cm/yr", "mm/year", 300),
        (15.2, "cm", "mm", 152),
        (90, "min", "h", 1.5),
        (1.5, "mm/min", "mm/h", 90),
        (36, "km/h", "m/s", 10),
        (1250, "L/s", "m³/s", 1.25),
        (0.3, "%", "m/km", 3),
        (0.3, "m/year", "mm/year", 300),
        (1, "km**2", "m2", 1_000_000),
        (1, "square kilometre", "ha", 100),
    ],
)
def test_convert_value(value: float, source: str, target: str, expected: float) -> None:
    assert convert_value(value, source, target) == expected


@pytest.mark.parametrize("value", [True, "1", float("nan"), float("inf"), 10**1_000])
def test_invalid_magnitude(value: object) -> None:
    with pytest.raises(ValueError, match="finite"):
        convert_value(cast("float", value), "m", "km")


@pytest.mark.parametrize(
    ("source", "target"),
    [
        ("unknown", "unknown"),
        ("km", "km²"),
        ("mm/year", "mm"),
        ("mm/year", "mm/h"),
        ("mm/h", "m/s"),
        ("m/year", "m/s"),
        ("degree", "m/km"),
        ("2 km²", "km²"),
        ("m*s/s", "m"),
    ],
)
def test_incompatible_or_unknown_units(source: str, target: str) -> None:
    with pytest.raises(ValueError, match=r"Unknown unit|Incompatible units"):
        convert_value(1, source, target)


def test_bad_labels_and_conversion_overflow() -> None:
    with pytest.raises(ValueError, match="explicit text"):
        convert_value(1, cast("str", []), "m")
    assert Quantity(1, cast("str", [])).value_in("m") is None
    with pytest.raises(ValueError, match="out of range"):
        convert_value(1e308, "km", "mm")
    with pytest.raises(ValueError, match="out of range"):
        convert_value(5e-324, "mm", "km")


def test_quantity_reexports_and_conversion_provenance() -> None:
    assert arr1987.Quantity is kimberley.Quantity is wheatbelt.Quantity is Quantity
    original = Quantity(1, "ha")
    converted = original.to("m²").to("km²")
    assert converted.value_in("km²") == 0.01
    assert converted.value_in("km2") == 0.01
    assert converted.value_in("ha") is None
    assert converted.supplied is original
    assert converted.to("km²") is converted


@pytest.mark.parametrize(
    ("supplied", "expected"),
    [
        ("km2", "km²"),
        ("km^2", "km²"),
        ("km**2", "km²"),
        ("square kilometre", "km²"),
        ("square kilometer", "km²"),
        ("mm/yr", "mm/year"),
        ("millimetre", "mm"),
        ("hr", "h"),
        ("percent", "%"),
        ("degree", "deg"),
        ("m**3/s", "m³/s"),
        ("litre/second", "L/s"),
    ],
)
def test_equivalent_spellings(supplied: str, expected: str) -> None:
    quantity = Quantity(7.25, supplied)
    assert quantity.matches_unit(expected)
    assert quantity.value_in(expected) == 7.25
    converted = quantity.to(expected)
    assert converted.supplied is quantity
    assert converted.value == 7.25


def test_conversion_respects_exact_slope_limit() -> None:
    assert convert_value(nextafter(0.3, 0), "%", "m/km") < 3
    assert convert_value(0.3, "%", "m/km") == 3
    assert convert_value(nextafter(0.3, 1), "%", "m/km") > 3
    assert not Quantity(0.3, "%").matches_unit("m/km")
    assert not Quantity(100, "ha").matches_unit("km²")
    assert not Quantity(1, "unknown").matches_unit("unknown")
