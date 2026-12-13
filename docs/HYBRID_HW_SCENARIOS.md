# Scenario P&L for three-factor Bermudan option strips

This is a **qf-equity extension**, not a QuantLib port. It adds paired
portfolio repricing to the [dated hybrid Bermudan pricer](HYBRID_HW_CURVES.md).

```sh
fpm run --profile release hybrid_hw_scenarios_demo
fpm test --profile release test_hybrid_hw_scenarios
```

Use `hybrid_hw_bermudan_dated_scenarios` from `qf_hybrid_hw_bermudan` for
Gregorian ordinal dates and discount curves, with ACT/365 Fixed year
fractions. Supply one rate and one continuous dividend-yield curve per
scenario, both valued on the common `asof` date. The first scenario is the
baseline. Curves need to cover the expiry or permit extrapolation. The
number of curves specifies the number of scenarios. The curve inputs set
the carry and expiry; the flat carry and horizon fields of the common
hybrid model are not used in this entry point.

For year-fraction inputs use `hybrid_hw_bermudan_scenarios`, with an array
of `hybrid_hw_carry_scenario` values. Assign its optional allocatable
`rate_path` and `yield_path` members with validated `forward_path` values.
An unallocated member uses flat carry from the common model. See
`app/hybrid_hw_scenarios_demo.f90` for the dated entry point.

For spot and/or initial-volatility shocks, pass one
`hybrid_hw_market_shock` per scenario as the optional `equity_shocks`
argument to the dated API, or set `scenarios(i)%equity_shock` for
fractional inputs. `spot_pct=5` raises spot by 5%;
`initial_vol_points=5` adds 0.05 to `sqrt(v0)` while keeping
long-run variance and all other model parameters fixed. Both fields
default to zero.

- A strip contains calls and puts at any supported strikes, with signed
  quantities. Include the contract multiplier in the quantity if desired.
- One expiry, one exercise schedule, one base spot, one base stochastic model, and
  the same pre-/post-cash decision conventions apply to the entire strip
  and all scenarios.
- Supply the common list of ex-dates (or year fractions) and one column
  of cash amounts per scenario. Include zero in a column to remove a cash
  drop in that scenario. To move an ex-date, include both dates in the
  common list, with a zero at the unused date. Zero keeps the grid node
  but does not count as a remaining dividend when making an exercise
  decision. Deterministic rate/yield curve knots don't add simulation
  nodes. Adding grid dates can change the random stream compared with a
  standalone strip.
- The fitted exercise policy is specific to the option and scenario.
  Training draws are independent of pricing draws, but each is shared
  across scenarios. On each pricing path the pricer sums signed,
  discounted leg proceeds, then differences the scenario and baseline.
  This retains covariance both across legs and across scenarios.
- Each result reports `legs` (per-option pricing diagnostics), signed
  `leg_pnl`, portfolio `price`, its `standard_error`, `pnl` versus the
  baseline, and its `paired_error`. Error bars describe pricing-path
  sampling with the fitted policies held fixed. They do not measure
  training, discretization, or model uncertainty.
- Check `status` before using a result. Invalid scenarios do not poison
  valid scenarios. If the baseline is invalid, valid absolute values
  are still returned but P&L fields are not available (NaN). Up to 64
  scenarios and 256 legs are supported, subject to simulation work limits.

The test includes independent Gaussian quadrature for a shock that moves
both exercise boundaries, a zero-cash grid test, and a pathwise discount
identity under equal rate and yield shocks with stochastic rates.
