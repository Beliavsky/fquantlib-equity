# Exercise-time European control for Bermudan portfolios

**qf-equity extension, not a QuantLib port.** The option
`--stopping-cv` is an alternative to `--european-cv`; neither is the
default. Both use the same exercise policy, fitted on training paths
without the control.

For each eligible Bermudan, the control is the corresponding European
option with the same strike, side and expiry. Its known mean is the
analytic European Black–Scholes/Hull–White price. At early exercise the
control pays the conditional European value in time-zero units. If the
Bermudan is held to expiry, the control is the actual discounted expiry
payoff. At time-zero exercise it is the analytic mean on every path.
The European value in time-zero units is a martingale under the
simulation measure, so stopping at the trained policy's exercise time
preserves its mean. In a paired scenario run each scenario stops at
its own policy's exercise time.

For a leg maturing at `T` inside a simulation with numeraire date `H`,
the weighted bond used in the Black formula is
`W_H(u) * P(u,T) = P(0,T) * (W_H(u)/W_T(u))`. Here `W_H(u)` is the
simulation's inverse-numeraire weight normalized to time zero.
The weighted stock input is `W_H(u) * S(u) * Q(u,T)`, where `Q(u,T)`
is the remaining continuous dividend yield factor. The remaining
equity/rate integrated volatility is precomputed for each possible
exercise date. The shorter leg's conditional bond matters even when
the rate curve is flat.

The [terminal-control eligibility rules](HYBRID_HW_EUROPEAN_CV.md)
also apply here: constant equity volatility in every scenario, no
positive cash dividend affecting the matched European claim, at least
512 final paths and no covariance clipping on the actual grid. Without
a usable control the runner returns ordinary Monte Carlo. This is not a
method for lowering exercise-policy bias or accounting for policy-fitting
uncertainty.

The CSV adds `stopping_cv`, `cv_beta` and `cv_pilot_paths`. The
`cv_pilot_mean`, `cv_pilot_se`, `cv_pilot_pnl` and `cv_pilot_pnl_se`
columns are signed, unadjusted portfolio control statistics on the pilot
sample, not final prices or their error bars. They appear on TOTAL rows
when the pilot has valid control samples, even if it determines there
is no useful coefficient. The optional Fortran arguments are
`stopping=.true.` and `diagnostics=` (array of
`hybrid_hw_cv_diagnostic`) on `hybrid_hw_dated_calendar_cv`.

## Reproduce

```text
fpm run --profile release hybrid_hw_scenario_csv -- fixtures/hybrid_stopping_cv_csv/positions.csv fixtures/hybrid_stopping_cv_csv/scenarios.csv fixtures/hybrid_stopping_cv_csv/model.csv fixtures/hybrid_stopping_cv_csv/exercise.csv --stopping-cv
```

In this one-share put example (180,000 final paths), the paired
P&L standard error was $0.01265 with the terminal control and $0.00247
with the exercise-time control. The independent exact-policy P&L
was +$3.03707 per share. The tests compare raw pilot means and prices
with a Gaussian quadrature reference both with and without the
zero-quantity seven-year leg. Deterministic rates, signed correlation,
dated curves, exercise at time zero, expiry-only equality and fallback
are also tested. Savings vary by portfolio and scenario.
