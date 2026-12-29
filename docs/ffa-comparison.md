# AEP conventions and FFA Toolkit exchange

The frequency helpers in `ryan_hydrology.functions.hydrology.event_frequency` take
explicitly named inputs. Use `aep_fraction_to_percent(0.01)` for `1.0` percent and
`aep_percent_to_fraction(1.0)` for `0.01`. These scale conversions include zero and
one as fraction endpoints. An annual return period requires a positive AEP. A
Poisson event rate requires an AEP strictly between 0% and 100%.

| Source coordinate | Example | Annual AEP percent |
| --- | --- | --- |
| FFA Toolkit non-exceedance fraction F | `0.99` | `100 × (1 − F)` ≈ `1` |
| FFA Toolkit `input_annual_exceedance_probability` | `0.01` | `100 × AEP` = `1` |
| Annual 1 in X denominator, including RFFE 2016 v1 source label `aep` | `2` | `100 / X` = `50` |
| Partial-series ARI under a Poisson assumption | `2` years | `100 × (1 − exp(−1 / ARI))` ≈ `39.35` |

Retain the original event notation and basis. Use `aep_from_ari` with its explicit
`basis` argument or `aep_from_ey` for an independent Poisson event rate. See the
[FFA Toolkit frequency conventions](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/frequency-conventions.md).

## Compare an at-site FFA result with regional estimates

`read_ffa_comparison` reads a completed FFA Toolkit CLI `results.json` with schema
`ffa-analysis-report/1`. It selects one named point discharge estimand and retains
its source row number, exact F and AEP fractions, source discharge and unit, run
identities and a comparison value in m³/s. It accepts the discharge units in the
Core conversion registry plus FFA aliases `cumec`, `cumecs` and `l/s`. For a report
with an unsupported unit, use a producer report with an explicit supported unit.

Deterministic fitted quantiles, quantiles at expected parameters, posterior mean
and median quantiles, and posterior predictive quantiles are separate selections.
Read the source report for all interval rows, warnings and qualification metadata.
The adapter carries the producer's source and settings hashes as identifiers.
Keep the original output directory and use `ffa compare` where applicable for
source snapshot custody checks. Review the gauge-to-catchment correspondence and
event basis before pairing results. All exchanged results are comparison-only.

In the [Ryan Tools regional comparison workbook](https://github.com/Chain-Frost/ryan-tools/pull/456),
use the **Flow Results** fields `catchment_id`, `method` and `aep_percent` to align
the review rows. Keep `source_ari_years`, `nominal_aep_percent`, `aep_convention`,
`status`, `source`, `reason` and `warnings` with the regional values. Keep RFFE
`lower_m3s` and `upper_m3s` as separate RFFE bounds. Blank flows represent
unavailable estimates. A nominal partial-series ARI label of 50% can correspond to
39.35% annual AEP, so it will have no match to an at-site 50% AEP quantile.

### Reproducible synthetic example

With the FFA Toolkit CLI and this package installed, generate the bundled GEV
example report in a working directory. Use new directories for the outputs.

```console
ffa examples --output examples
ffa fit --ams examples/fixed-gev-ams.csv --settings examples/fixed-gev-settings.json --output fixed-gev-report
```

Save these artificial regional rows as `regional.csv`. The field names match the
regional workbook. The data are for exercising the exchange only.

```csv
catchment_id,method,source_ari_years,nominal_aep_percent,aep_percent,flow_m3s,lower_m3s,upper_m3s,status
DEMO,ARR_RFFE,,1,1,22,11,44,EXTERNAL_RESULT_REVIEW
DEMO,ARR_RFFE,,50,50,,,,RFFE_NOT_IMPORTED
DEMO,FLAVELL_PILBARA_2000,2,50,39.346934028736655,16,,,CALCULATED_REVIEW
```

Run this comparison from the same directory. The tolerance covers floating-point
rounding for these example coordinates. An unavailable flow or annual AEP stays
unavailable, and an unmatched AEP stays unmatched.

```python
from csv import DictReader
from math import isclose
from pathlib import Path

from ryan_hydrology.functions.hydrology.ffa_exchange import read_ffa_comparison

at_site = read_ffa_comparison(
    Path("fixed-gev-report/results.json"), estimand="deterministic_fitted_quantile"
)
print(at_site.status, at_site.method_id, at_site.estimand)
with Path("regional.csv").open(encoding="utf-8-sig", newline="") as source:
    for row in DictReader(source):
        if row["catchment_id"] != "DEMO":
            continue
        method, status = row["method"], row["status"]
        if not row["flow_m3s"] or not row["aep_percent"]:
            print(method, status, "regional value unavailable")
            continue
        regional_aep = float(row["aep_percent"])
        matches = [
            point for point in at_site.points
            if isclose(point.aep_percent, regional_aep, rel_tol=0.0, abs_tol=1e-14)
        ]
        if len(matches) != 1:
            print(method, status, "no unique at-site AEP match")
            continue
        print(method, status, regional_aep, matches[0].flow_m3s, row["flow_m3s"],
              row["lower_m3s"], row["upper_m3s"])
```

At 1% AEP the fitted quantile is about 21.675 m³/s alongside the synthetic regional
estimate of 22 m³/s and RFFE bounds of 11 and 44 m³/s. The missing 50% RFFE row
and the unmatched partial-series row remain visible. The example requires no
workbook changes or dependencies between the installed hydrology and FFA packages.
