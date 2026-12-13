# Analytic European option benchmark in the scenario CSV runner

This **qf-equity extension** makes the existing
[Black–Scholes/Hull–White analytic engine](BSM_HULL_WHITE.md) available from
the [mixed-expiry CSV runner](HYBRID_HW_SCENARIO_CSV.md). The integrated
variance formula is a targeted QuantLib port already in the library; the
portfolio reporting and eligibility rules are new.

Append one of these options to the end of the usual CSV command:

- `--bsm-hw=compare`: run the existing hybrid Monte Carlo simulation and
  append analytic prices, P&L and MC-minus-analytic differences.
- `--bsm-hw=only`: run the analytic reference without any training or
  pricing simulations. It returns per-leg results even when the whole
  portfolio is ineligible. The model CSV still requires the standard
  numeric fields, but the simulation settings do not affect results.
- With neither option, the original Monte Carlo columns and behavior
  are unchanged. These flags are alternatives to, not combined with,
  `--greeks=...`.

Run this as one line from the package directory to compare European
versions of the example positions, without fixed cash dividends:

```text
fpm run --profile release hybrid_hw_scenario_csv -- fixtures/hybrid_scenario_csv/positions.csv fixtures/hybrid_scenario_csv/scenarios_equity.csv fixtures/hybrid_scenario_csv/model.csv - fixtures/hybrid_scenario_csv/curves.csv - --bsm-hw=compare
```

## Eligibility and interpretation

A leg must be expiry-only, with no positive fixed cash dividend between
valuation and its expiry payoff. A dividend **after its expiry** is
irrelevant; one **on its expiry date** is also irrelevant if payment
of the option payoff is set to `PRE`. A zero cash amount is not a
dividend. The model supports deterministic dated rate and continuous
dividend-yield curves with signed stock/rate correlation, and applies
spot, initial-volatility and curve shocks for the corresponding scenario.
Analytic carry is evaluated at each leg's expiry; a shorter covered leg
can still price if the supplied curve does not cover a longer leg.

- `same_model` means the shocked hybrid model's equity variance is
  constant: vol-of-vol is zero and either mean reversion is zero or
  initial variance equals long-run variance. The analytic formula is an
  exact reference for that continuous-time model, up to numerical
  precision. Monte Carlo differences include sampling and discretization.
- `frozen_initial_vol` means the reference keeps the **shocked initial
  equity volatility** constant through expiry. It is a different model
  if variance is stochastic or would mean-revert from its initial value.
  In that case an MC-minus-analytic difference also includes model
  differences; it is not an estimate of numerical error alone.
- Ineligible legs have named statuses and blank numeric fields. An
  analytic `TOTAL` is available only if all nonzero positions price.
  Analytic P&L requires a corresponding valid BASE value. The comparison
  columns are blank unless both the Monte Carlo and analytic quantities
  exist. The analytic values have no simulation error bars.
- In compare mode missing analytic benchmarks do not turn a successful
  Monte Carlo run into an error. In only mode an incomplete scenario
  total produces a nonzero exit code, but available per-leg values are
  written first. No early-exercise or cash-dividend approximation is
  substituted silently.

The pure Fortran equivalent is `hybrid_hw_dated_calendar_bsm` in
`qf_hybrid_hw_bermudan`. It returns analytic leg and total values and
statuses per scenario, plus a flag for the constant-variance model match.

The CSV tests include a separate integrated-variance quadrature and
discounted Black calculation, same-model Monte Carlo comparisons,
short-expiry cash timing, curve status isolation and legacy parity.
