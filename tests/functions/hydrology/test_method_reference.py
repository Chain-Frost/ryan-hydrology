"""Engineering evidence for the installed regional comparison catalogue."""

from pathlib import Path

import pytest

from ryan_hydrology.functions.hydrology.arr1987.catalogue import SOURCE_SHA256
from ryan_hydrology.functions.hydrology.regional_methods import method_catalogue, method_info


@pytest.mark.parametrize("identifier", method_catalogue())
def test_regional_evidence(identifier: str) -> None:
    info = method_info(identifier)
    assert info.audit is not None
    assert info.audit.references[0].role == "method"
    assert info.audit.references[0].locator
    assert info.audit.defaults
    assert info.audit.basis_evidence
    assert tuple(event.source_ari_years for event in info.frequencies) == info.aris

    repository = Path(__file__).resolve().parents[3]
    for check in info.audit.verification:
        path, _, test = check.test.partition("::")
        assert f"def {test}(" in (repository / path).read_text(encoding="utf-8")
        assert check.tolerance
    assert {check.level for check in info.audit.verification} >= {"V2"}


def test_original_ari_is_distinct_from_annual_exceedance_probability() -> None:
    historical = method_info("ARR1987_PILBARA_IFM")
    current = method_info("FLAVELL_PILBARA_2000")
    unresolved = historical.frequencies[0]
    partial = current.frequencies[0]
    assert unresolved.source_ari_years == partial.source_ari_years == 2
    assert unresolved.reciprocal_label_percent == partial.reciprocal_label_percent == 50
    assert unresolved.basis is unresolved.aep_percent is None
    assert partial.basis == "partial"
    assert partial.aep_percent == pytest.approx(39.34693402873666, rel=1e-14, abs=0)


def test_pilbara_factor_and_equation_sources_are_distinct() -> None:
    audit = method_info("ARR1987_PILBARA_IFM").audit
    assert audit is not None
    equation, factors = audit.references
    assert equation.sha256 == SOURCE_SHA256
    assert "eq 1.31" in equation.locator
    assert factors.role == "supporting publication"
    assert "Table 2.2" in factors.locator
    assert factors.url is not None
    assert factors.url.startswith("https://www.mainroads.wa.gov.au/")
    (published,) = (check for check in audit.verification if check.level == "V3")
    assert "5.37 m/km exceeds" in published.scope


@pytest.mark.parametrize("identifier", ["ARR1987_KIMBERLEY_PRM", "ARR1987_MITCHELL_PLATEAU_PRM"])
def test_kimberley_runoff_ratio_provenance_remains_secondary(identifier: str) -> None:
    audit = method_info(identifier).audit
    assert audit is not None
    (secondary,) = (source for source in audit.references if source.role == "secondary")
    assert "p.37" in secondary.locator
    assert "Book IV p.19" in secondary.locator
    assert secondary.url is not None
    assert secondary.url.endswith(".pdf#page=37")
