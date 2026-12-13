# European control variates in the portfolio CSV runner

`--european-cv` is a **qf-equity extension** using the existing European
Black–Scholes/Hull–White benchmark. It reduces sampling noise without
changing the exercise rule or removing paths from the portfolio.
It is distinct from `--mixed`, which replaces eligible valuations with
exact prices and skips Monte Carlo for those legs.

For an eligible Bermudan leg, the simulator already calculates what the
same option would pay if held to expiry on each path. Let `X` be the
ordinary discounted cash flow, `C` the hold-to-expiry cash flow on that
same path, and `mu` its known European price. The adjusted sample is
`X - beta*(C - mu)`. No new contract has to be added to the input.
If the book has eligible Bermudans, controls come from those legs only,
so an actual European hedge does not cancel the control. For a European-only
book the control is the payoff itself.

The pilot uses between 256 and 8,192 additional pricing paths, separate
from exercise-policy training and the requested final pricing paths.
With more than one scenario, it fits one coefficient from the pooled
covariance and variance of the **paired signed portfolio changes**.
If those changes contain no control variation, it fits from the BASE
level instead. The coefficient is kept fixed across BASE and stresses
and bounded to [-4, 4]. Portfolio value, P&L, and error bars are computed
from the adjusted final pricing paths only. The pilot coefficient is
not a guarantee of a smaller error for every book, particularly with
few paths or if level error matters more than paired P&L error.

For a Bermudan book, [`--stopping-cv`](HYBRID_HW_STOPPING_CV.md) is an
alternative that values the same control at each path's exercise date.

## Eligibility

The benchmark requires constant equity volatility in every requested
scenario and at least 512 final pricing paths. It supports deterministic
rates and stochastic Hull–White rates, including signed stock–rate
correlation, on flat curves or dated rate and continuous-yield curves.
A positive cash dividend affecting the matching European payoff makes
that leg ineligible across the whole run.

The stochastic-rate control uses the payoff's **path-dependent cash-flow
weight**, including for legs expiring before the book's simulation
numeraire date. If the path engine would cap the stock–rate covariance
on any step of the actual grid, the run keeps ordinary Monte Carlo and
reports `not_applied`. That cap can change the simulated payoff mean;
the unclipped analytic price would not be a valid anchor. The guard
does not change the underlying simulator. Stochastic equity variance
is also ineligible. If no suitable control is fitted, the reported
values are the ordinary Monte Carlo results.

The CSV adds `european_cv` on each row and `cv_beta` and `cv_pilot_paths`
on TOTAL rows. `unit_price` and `pnl` for a controlled leg are the adjusted
estimates. `early_exercise_fraction` still describes the simulated policy.
An all-European book whose entire signed payoff is a control has beta 1
and recovers the exact price to roundoff.

## Example

From the project root, use the same hedge sample as the mixed-engine guide:

```text
fpm run --profile release hybrid_hw_scenario_csv -- fixtures/hybrid_mixed_csv/positions.csv fixtures/hybrid_mixed_csv/scenarios.csv fixtures/hybrid_mixed_csv/model.csv fixtures/hybrid_mixed_csv/exercise.csv --european-cv
```

To see the larger effect on a single Bermudan, remove the European row from
a copy of the positions file. Omit the flag for unadjusted simulation.
For a stochastic-rate example, replace `hybrid_mixed_csv` with
`hybrid_stochastic_cv_csv` in the command. The fixture includes a
zero-quantity seven-year leg to set the simulation numeraire, while
pricing a two-year put. The regression compares raw, uncontrolled
Monte Carlo prices and paired sampling moments to an independent
Gaussian calculation at multiple grids and horizons before testing the
controlled estimator. This is important because a fully controlled
European price could reproduce an incorrect analytic anchor exactly.

The pure Fortran API is `hybrid_hw_dated_calendar_cv` in
`qf_hybrid_hw_bermudan`.
