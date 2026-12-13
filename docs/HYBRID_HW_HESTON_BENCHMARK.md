# Heston–Hull–White benchmark for CSV scenarios

This **qf-equity extension** connects the existing independent-rate,
QuantLib-derived European pricer to the [scenario CSV runner](HYBRID_HW_SCENARIO_CSV.md).
It retains Heston's stochastic variance and stock–variance correlation. The
Fourier integration uses the rate and yield discount factors at each leg's
expiry. Spot and initial-volatility shocks apply before pricing; the long-run
variance and other model parameters are unchanged.

Append `--heston-hw=compare` to keep Monte Carlo and add analytic prices,
signed values and P&L. The `mc_minus_heston_hw_*` columns report differences
where both numbers are available. For fast analytic-only repricing, use
`--heston-hw=only`. Neither changes the existing `--bsm-hw` or `--greeks`
behavior; select at most one mode.

An eligible leg has no early exercise dates and no positive cash dividend
affecting its payoff. Cash on expiry is allowed if the payoff is explicitly
pre-drop. A nonzero stock–rate correlation with nonzero Hull–White rate
volatility is rejected for this benchmark; the code does not silently set
correlation to zero or substitute the H1–HW approximation. With zero rate
volatility there is no rate shock and that correlation is immaterial.

Ineligible legs, missing curve coverage, and numerical failures have a status
and blank analytic values. Successfully priced legs are still shown. The
analytic TOTAL is blank if any nonzero position does not price, and a P&L
requires both a scenario valuation and the matching BASE valuation. In
analytic-only mode an incomplete scenario returns exit code 2 after writing
the CSV. In compare mode that analytic status alone does not fail a successful
Monte Carlo run.

## Runnable example

From the project root (one line, usable in Windows Command Prompt as well):

```text
fpm run --profile release hybrid_hw_scenario_csv -- fixtures/hybrid_heston_csv/positions.csv fixtures/hybrid_heston_csv/scenarios.csv fixtures/hybrid_heston_csv/model.csv - fixtures/hybrid_heston_csv/curves.csv --heston-hw=only
```

The example has a six-month call and two short three-year puts on dated curves.
Swap the last flag for `--heston-hw=compare` to include simulation.

The pure Fortran entry point is
`hybrid_hw_dated_calendar_heston` in `qf_hybrid_hw_bermudan`. It accepts the
same input and returns the same result type as `hybrid_hw_dated_calendar_bsm`.
Successful analytic rows are labeled `same_model`, not `frozen_initial_vol`.

The standard-library Python test `tools/test_hybrid_hw_heston_csv.py` compares
the executable with a separate real integrated-CIR Laplace-transform
quadrature. It checks dated carry and equity shocks, signed P&L, two rate
models giving the same variance at the long expiry but not the short expiry,
the zero rate volatility limit, and rejection of unsupported legs.
