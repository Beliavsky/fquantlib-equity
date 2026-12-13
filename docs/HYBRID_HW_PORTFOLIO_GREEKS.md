# Paired portfolio delta and initial-volatility vega

This is a **qf-equity extension**. It uses the
[mixed-expiry hybrid Bermudan engine](HYBRID_HW_CALENDARS.md) and reports
sensitivities of the **signed, multiplier-adjusted portfolio**, not
an average of per-contract Greeks. European legs can be mixed in.

## CSV command

From the package directory, run as one line:

```text
fpm run --profile release hybrid_hw_scenario_csv -- fixtures/hybrid_scenario_csv/positions.csv fixtures/hybrid_scenario_csv/scenarios.csv fixtures/hybrid_scenario_csv/model.csv fixtures/hybrid_scenario_csv/exercise.csv fixtures/hybrid_scenario_csv/curves.csv fixtures/hybrid_scenario_csv/dividends.csv --greeks=1,1 > greeks.csv
```

Append `--greeks=SPOT_PCT,VOL_POINTS` as the last argument, replacing the
example's two numbers. Here `1,1` requests a full symmetric bump of
±1% of spot and ±1 percentage point of initial volatility. The two
bump sizes are then halved automatically. The same input files and
optional-file conventions apply as in the
[CSV guide](HYBRID_HW_SCENARIO_CSV.md). Greek mode uses BASE carry and cash
amounts; the scenario input is validated, but named stresses are not
applied. The shared ex-date grid still includes any dates specified
only by stresses, so perturbations can be reproduced in the ordinary
scenario mode with the same grid. Greek mode writes a different CSV
with one row each for `delta` and `initial_vega`.

## How to read the estimates

- **Delta:** change in portfolio PV per one currency unit of spot.
- **Initial-volatility vega:** change in portfolio PV per one volatility
  point (0.01) added to `sqrt(v0)`. Long-run variance, mean reversion,
  vol-of-vol, carry and fixed cash amounts do not move.
- **`estimate`, `se`:** centered difference and paired sampling
  standard error at the smaller bump. `half_bump` is its single-sided
  size in the units of the Greek (currency or volatility points).
- **`coarse_estimate`, `coarse_se`:** same calculation at the larger bump.
- **`half_minus_full`, `half_minus_full_se`:** smaller-bump estimate
  minus larger-bump estimate, and the sampling error of that difference
  on the *same* paths. A difference large in relation to its standard
  error suggests bump sensitivity. It is not a numerical convergence
  guarantee; near an exercise boundary the estimate can change as the
  fitted exercise decisions change.

The fit is repeated separately on each bumped market. It uses training
paths disjoint from the pricing paths. The eight valuations share
primitive shocks across both widths, both signs and all legs. Discounted
cash-flow differences are taken within each held-out path before
computing sampling errors. Reported errors condition on the fitted
exercise rules and do not cover training variation or time-grid bias.

If a symmetric bump leaves the model domain, the affected Greek is
invalid, not silently replaced by a one-sided derivative. For example,
a two-point initial-volatility bump is invalid from a 1% baseline.
A valid output on the other axis is still printed and the CLI exits
nonzero. Try a smaller bump if its full range is outside the model bounds.

## Fortran API

Use `hybrid_hw_dated_calendar_greeks` or `hybrid_hw_calendar_greeks`
from `qf_hybrid_hw_bermudan`. They are pure and return
`hybrid_hw_portfolio_greeks`, containing `delta` and `initial_vega`,
each with its own status, full and half estimates, and paired errors.
Pass a single baseline set of curves and optional cash dates and amounts.
The fractional API also accepts flat carry from the model when curves
are absent. Both dimensions use the portfolio's shared grid.

Run `fpm test --profile release test_hybrid_hw_greeks` for the analytic
delta, vega, cross-bump error, and infeasible-bump checks.
