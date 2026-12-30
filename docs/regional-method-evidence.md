# Regional flood method evidence

**Equation review is ongoing.** Some regional flood equations still require
independent checks against the primary source and worked calculations.
Before relying on an estimate, check the equation variant, coefficients,
units and calibration range for that catchment and event. Passing examples
and regression tests only cover the cases they exercise.

Track [equation review](https://github.com/Chain-Frost/ryan-hydrology/issues/36)
separately from [ARR1987 frequency conventions](https://github.com/Chain-Frost/ryan-hydrology/issues/33).
The Kimberley and Mitchell Plateau runoff ratios below are one outstanding
source check.

Use `method_info` from the `analysis` extra to inspect a regional comparison
before supplying catchment data. The result includes requirements, numerical
bounds, original recurrence intervals and calculation caveats. Each audit
lists references in order of role, the evidence for the frequency convention,
the defaults and explicit choices, and the numerical checks.

```python
from ryan_hydrology.functions.hydrology.regional_methods import method_info

info = method_info("ARR1987_PILBARA_IFM")
print(info.requirements)
for limit in info.bounds:
    print(limit.field, limit.minimum, limit.maximum, limit.unit, limit.kind)

assert info.audit is not None
for reference in info.audit.references:
    print(reference.role, reference.citation, reference.locator)
for check in info.audit.verification:
    print(check.level, check.scope, check.tolerance)

event = info.frequencies[0]
assert event.source_ari_years == 2
assert event.reciprocal_label_percent == 50
assert event.basis is None
assert event.aep_percent is None
```

`reciprocal_label_percent` is 100 divided by the ARI in years. Treat it as
a display label. Use `aep_percent` for annual exceedance probability. For Flavell, the existing comparison
convention supplies a partial-series interpretation under a Poisson model.
For example, 2 years converts to about 39.35% AEP. ARR1987 flood-method
frequency basis remains unresolved for the supplied source excerpt. Supply
independently reviewed frequency evidence before aligning those estimates
with at-site AEPs. See [FFA exchange](ffa-comparison.md) for probability units
and comparison requirements.

## Reading the audit

| Record | Interpretation |
| --- | --- |
| `method` | Primary equation or method source and locator. An excerpt digest identifies the bytes consulted. |
| `supporting publication` | A separate publication supplies tabulated inputs or corroborates an equation. |
| `secondary` | A secondary source supplies a value pending primary-source confirmation. |
| `implementation policy` | A software choice, such as using 2000 sample bounds as a conservative proxy for the Flavell 2006 branch. |
| `bounds` | Each bound carries its unit and role, such as sample range, physical constraint or table extent. |
| `defaults` | Applied conventions and cases that require an explicit choice. |

The primary Pilbara ARR1987 index equation is Book IV p.19 eq. 1.31. Main
Roads Western Australia provides a parallel equation in Table 2.1 and
the event factors in Table 2.2. The implementation uses log-log
interpolation within the area nodes. These tabulated inputs and the
source equation have distinct origins.
[Main Roads Western Australia, Streamflow Based Methods](https://www.mainroads.wa.gov.au/technical-commercial/technical-library/road-traffic-engineering/drainage-waterways/bridge-waterways/streamflow-based-methods/)

For Kimberley and Mitchell Plateau PRM, the numerical runoff ratios
come from the study's Appendix 1 (PDF p.37). They still require confirmation
against Book IV p.19.
[Thunderbird Baseline Surface Hydrology Study](https://mbsenvironmental.com.au/wp-content/uploads/2023/10/A5-Mine-Site-Development-Envelope-Surface-Hydrology-Study.pdf#page=37)

## Verification levels

| Level | Evidence |
| --- | --- |
| V0 | Experimental. Numerical verification is pending. |
| V1 | Internal regression or synthetic contract check. |
| V2 | Independent analytical solution or numerical calculation. |
| V3 | Published worked example or qualified external comparator. |
| V4 | Representative project evidence for an explicit engineering use. |

Each level describes a particular check, input and result. Use the test
locator and tolerance to interpret its scope. The catalogue records V2
numerical checks for the available branches. The Flavell Pilbara tests
compare both branches at a published table knot and at an off-knot area
against independently evaluated decimal targets. A V3 check compares five
ARR1987 Pilbara index-flow outputs to Book IV Example 2 at the published
area and mean annual rainfall. The example slope exceeds the conservative
sample bound, so the check isolates the arithmetic using an in-range
synthetic slope and the applicability test rejects the original slope.
The 1% relative tolerance accommodates the rounded published flow
estimates. Review site applicability independently using the
catalogue bounds and caveats. Representative V4 evidence is pending.

- [Flavell Pilbara numerical checks](../tests/functions/hydrology/regional_benchmarks/test_pilbara.py)
- [ARR1987 factor and published arithmetic checks](../tests/functions/hydrology/regional_benchmarks/test_regional_factors.py)
- [ARR1987 applicability screening checks](../tests/functions/hydrology/arr1987/test_arr1987_screening.py)
