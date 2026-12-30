# Rainfall adjustment, loss and closure evidence

These checks apply to the named variants and retain the original event, loss
and closure records. Regional source conventions remain under
[#33](https://github.com/Chain-Frost/ryan-hydrology/issues/33) and workbook
acceptance under [Ryan Tools #564](https://github.com/Chain-Frost/ryan-tools/issues/564).
See the [calculation standard](https://github.com/Chain-Frost/ryan-tools/blob/main/docs/ENGINEERING_CALCULATION_STANDARD.md#verification-evidence)
for evidence levels.

## BoM source intensity and burst losses

The [BoM Design Rainfall System](https://www.bom.gov.au/water/designRainfalls/)
supplies point intensity in mm/h or depth in mm by exact duration and event
token. The [BoM reader](../src/ryan_hydrology/bom_ifd.py) preserves the
source and converts intensity using the selected duration.
`screen_bom_ifd` in the [screening API](../src/ryan_hydrology/functions/hydrology/rainfall_loss_screening.py)
then multiplies the mm depth by the caller's ARF and rainfall multiplier
before applying losses. It does not derive the factors. The unity defaults
are conventional identity operations. Explicit ARFs in [0, 1] require an
entry for each selected event. A missing entry is an error. The multiplier
must be positive and finite. Probability tokens and duration in minutes
remain exact keys.

The [BoM adapter control](../tests/test_bom_ifd.py) is V2
(`test_adjusted_ifd_intensity_crosses_initial_loss_bound`). A synthetic
18.5 mm/h for 90 min gives 27.75 mm. Without adjustments and with a 10 mm
burst IL, zero continuing loss and one bin, excess is 17.75 mm. The
0.5 ARF and 2.0 multiplier cancel. Changing the multiplier to 1.5 gives
20.8125 mm gross and 10.8125 mm excess. These binary fractions allow an
absolute tolerance of 1e-12 mm for arithmetic, with zero relative tolerance.
When gross equals IL at 27.75 mm, the zero-screen status and depth are
exact even without a pattern. The control also rejects a supplied empty
ARF mapping.

The [loss screening guide](https://github.com/Chain-Frost/ryan-tools/blob/main/docs/RAIN_LOSS_SCREENING.md)
explains the separate IL/CL and IL/runoff-coefficient variants. The caller
selects exactly one continuing-loss model. The BoM route needs a burst IL.
A loss for the exact AEP overrides the caller-supplied fallback. Within a
duration schedule, a missing duration remains unresolved. With no selected
loss, the output remains unresolved. No universal IL, CL or coefficient
is adopted.

- V2, [screening tests](../tests/test_rainfall_loss_screening.py)
  `test_rounded_preburst_and_burst_patterns_preserve_storm_water_balance`.
  Normalising the supplied percentages yields 4 mm of preburst and 2 mm
  and 6 mm burst bins. With 7 mm storm IL and 4 mm/h CL, the final bin spends
  one sixth of its 15 min on the remaining IL. CL removes 5/6 mm during
  the rest of the bin. Excess and peak bin excess are 25/6 mm, and
  peak bin rate is 50/3 mm/h. The test uses a 1e-12 absolute floor in the
  output unit and zero relative tolerance. Nonmatching preburst patterns
  and a preburst greater than storm IL in the burst-reduction shortcut
  are covered by `test_preburst_per_tp_increments_requires_matching_pattern`
  and `test_preburst_overflow_requires_full_storm`.
- V2, [screening tests](../tests/test_rainfall_loss_screening.py)
  `test_runoff_coefficient_after_il_and_coefficient_zero`.
  (37 − 30) mm times 0.25 gives 1.75 mm. The comparison uses pytest's
  maximum of 1e-12 mm and 1e-6 times the reference magnitude. A zero
  coefficient gives an exact zero state even without a pattern.

## ARR manual climate losses

The [ARR v4.2 development provenance](https://github.com/Chain-Frost/hydrology-datapack/blob/b99ee3c5d423d440d048caefbd3effca01bb5afc/docs/SCENARIO_PREPARATION.md#wa-ifd-and-arr-loss-rate-intake--datapack-17)
identifies Book 1, Chapter 6, Table 1.6.3, pp. 168–169 as the rate-table
source. [The user-loss adapter](../src/ryan_hydrology/functions/hydrology/arr_user_climate_losses.py)
consumes dimensionless factors from the selected provider. It has a separate
calculation for 2030-referenced user losses. It neither computes nor
independently qualifies the provider factors. Use the required reference
year and complete-storm switch. The historical (1990) input applies the
target factors directly. The 2030 input divides each target factor by the
matching 2030 factor in the same pathway. Exact user event losses override
the user fallback, and without a user loss the provider selection stands.
Invalid factors, unknown scenarios and climate scaling of a runoff
coefficient fail closed. Burst IL cannot replace storm IL on a complete
storm with preburst.

V2, [user-loss tests](../tests/test_arr_user_climate_losses.py)
`test_current_2030_loss_reference_uses_same_ssp_relative_ratios` uses
synthetic 2050 SSP2 ratios 0.72/0.90 and 1.26/1.05. Applied to 50 mm
and 5 mm/h, these give 40 mm and 6 mm/h. The baseline case stays
50 mm and 5 mm/h. Comparisons use the maximum of a 1e-12 absolute floor
in mm or mm/h and a 1e-6 relative allowance. See
`test_duration_overrides_do_not_overwrite_other_durations_or_aep`
and `test_missing_2030_denominator_and_unknown_scenario_fail_closed`
for selection precedence and refusals. Provider release parity requires
the approved PyTUFLOW wheel and the project data described in
[the validation instructions](../AGENTS.md#validate-changes).

## Event basis and closure duration

[BoM probability terminology](https://www.bom.gov.au/water/designRainfalls/)
distinguishes EY, AEP and ARI. In the [event conversion API](../src/ryan_hydrology/functions/hydrology/event_frequency.py)
the caller supplies the annual or partial-series basis for ARI.
The [event frequency tests](../tests/functions/hydrology/test_event_frequency.py)
(`test_bom_published_rounded_values`, V3) compare the rounded BoM
partial-series rows with 100 times (1 − exp(−1/ARI)). At 2 years the
result rounds to 39.35% AEP. The comparison allows 0.005 percentage
points for display rounding and zero relative tolerance. The annual
reciprocal case is exactly 50% for the same numeric ARI under its own
basis (`test_rffe_denominators`). Neither conversion changes the source
frequency token. [Closure threshold and per-point basis qualification #8](https://github.com/Chain-Frost/ryan-hydrology/issues/8)
owns the remaining unit and event semantics work.

[Closure intervals](../src/ryan_hydrology/functions/hydrology/closure_intervals.py)
use strict exceedance. The project supplies the threshold in the same
units as the observations and an explicit maximum accepted gap, or
`None` to accept the finite adjacent spacing. Linear crossings are a
conventional interpolation default. Select `previous` explicitly for a
sample-and-hold interpretation. The first and last observed samples
bound the record. Closure crossing those limits is censored.
[Closure interval tests](../tests/functions/hydrology/test_closure_intervals.py)
(`test_collinear_samples_preserve_linear_crossing_duration`, V2) use a
1 m threshold on a triangular depth record. Crossings at 1 h and 4 h
give 3 h with linear interpolation. Adding collinear observations leaves
the endpoints and duration fixed. Holding the previous sample on the
refined record gives 2 h, from 2 h to 4 h. These exact binary fractions
use zero tolerance in hours. Equality and gap failure are covered by
`test_exact_threshold_splits_periods` and
`test_rejects_real_overruns_and_missing_samples`.

The [annualisation model](../src/ryan_hydrology/functions/hydrology/aatoc.py)
requires a declared annual-maximum AEP fraction, events/year, or
Poisson AEP fraction. Tail closure assumptions are caller supplied.
[V2 annualisation tests](../tests/functions/hydrology/test_aatoc.py)
(`test_annual_maximum_probability_integral_and_contributions`) use
D(p) = 10(1 − p) hours with p from 0 to 1. The triangular integral is
5 h/year, using the maximum of 1e-12 h/year and 1e-6 times the reference
magnitude for comparison. `test_uncovered_tails_are_partial_and_zero_is_valid`
keeps the incomplete result even when observed closure is zero.
[Closure review tests](../tests/functions/hydrology/test_closure_review.py)
(`test_observed_bracket_with_gaps_and_censoring`, V1/V2) keep missing or
invalid events unverified and retain open censoring flags. Such a bracket
does not supply a complete annualisation curve.

Use the [installed wheel checks](../AGENTS.md#validate-changes) for the
supported test environments. These controls cover the given arithmetic
and consumer choices. Site thresholds, event applicability, source
versions and acceptance require their own project evidence.
