"""Offline response parsing and input validation."""

import pytest

from ryan_hydrology.functions.hydrology.rffe import Catchment, parse_response

HTML = """<script>var results = [{"q":3.1,"label":"band ]"}]; var allCatchmentResults = [{'n':1,},];</script>"""


def test_parser() -> None:
    results, detail = parse_response(HTML)
    assert results.to_dict("records") == [{"q": 3.1, "label": "band ]"}]
    assert detail.to_dict("records") == [{"n": 1}]


@pytest.mark.parametrize(
    "html",
    ["", "results = []", "results = null; allCatchmentResults = [1]", "results = [1]", HTML + HTML, "results = ["],
)
def test_invalid(html: str) -> None:
    with pytest.raises(ValueError):
        parse_response(html)


@pytest.mark.parametrize("name", ["../a", "CON", "x\\y"])
def test_bad_name(name: str) -> None:
    with pytest.raises(ValueError):
        Catchment(name, 10, 117, -21, 117, -22)


def test_json_literals_and_trailing_commas() -> None:
    html = r"""results = [{"q":3.1,"lower":null,"label":"quote \" ,} ,]","flags":[true,false,],},];
    allCatchmentResults = [{"valid":false,},];"""
    results, detail = parse_response(html)
    assert results.to_dict("records") == [{"q": 3.1, "lower": None, "label": 'quote " ,} ,]', "flags": [True, False]}]
    assert detail.to_dict("records") == [{"valid": False}]
