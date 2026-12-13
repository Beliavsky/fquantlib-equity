# Heston Bermudan Monte Carlo

This is a **qf-equity extension**, not a translation of a QuantLib exercise
engine. It reuses the [targeted QuantLib QE-M path port](HESTON_MC.md).

See [dated Monte Carlo curves](STOCHASTIC_VOL_MC_CURVES.md) for nonflat rate and yield inputs.

```sh
fpm run --profile release --target heston_bermudan -- P 100 100 1 .055 .005 .032 1.4 .045 .55 -.72 .23 .50 .74 --refine
```

The arguments through correlation match `heston_mc_vanilla` (the initial and
long-run variance inputs are variances, not volatilities). The trailing
numbers are sorted exercise times in years, strictly before expiry.
Expiry is always included; use 0 to permit exercise at valuation. With no
early decisions the call delegates to European Heston Monte Carlo. Training,
pricing, and time resolution defaults are 32,768 paths, 65,536 paths, and
64 requested steps; use `--train=N`, `--price=N`, `--steps=N` or
`--seed=N` to override them. Fortran callers can use
`qf_heston_lsm:heston_bermudan_mc` with a `qf_exercise:exercise_schedule`.

Each interval between exercise times gets enough equal QE-M substeps to
respect the requested maximum step size (expiry divided by requested steps);
decisions always land on the original schedule. This can use more steps than
requested. No regression is performed at a simulation-only node.
An exact constant-variance case with flat carry reuses the constant-volatility Longstaff–Schwartz
engine with the same seed and reports zero Heston steps. Variance
clocks and Bates jumps are not supported by this Heston entry point.

## Fixed cash dividends

Cash handling is a **qf-equity extension**. Use one `--cash=TIME:AMOUNT`
per payment, in increasing order. Cash times are strictly between valuation
and expiry, and the amount is cash per share. A cash date does not itself
grant an exercise opportunity. When an exercise date coincides with a cash
drop, the default (or `--exercise-after-cash`) uses the post-drop spot.
Use `--exercise-before-cash` to use the pre-drop spot for the exercise
payoff at all coincident decisions. The convention selects one side per
date, not both. Roundoff-close events are merged at the cash date.

```sh
fpm run --profile release --target heston_bermudan -- C 107 100 1 .04 .015 .032 1.4 .045 .55 -.72 .23 .50 .74 --cash=.23:7 --cash=.60:2 --exercise-before-cash
```

Fortran callers can pass `dividends=dividends` from
`qf_cash:make_cash_dividends` and `exercise_before_cash=.true.` to
`heston_bermudan_mc`. The simulator floors post-drop spot at zero and
does not reset variance. Continuation always uses the post-drop spot
and current variance. An absorbed stock stays at zero; its put
continuation is the deterministic best discounted strike among the
future exercise dates. An expiry-only contract with cash uses the
same event simulation without fitting a policy. Zero-sized payments
are ignored without altering the simulation.


The backward fit uses in-the-money training paths and the six columns
`1, x, v, x*x, x*v, v*v`, where spot and variance are scaled and centered.
A reorthogonalized fit drops linearly dependent columns. If fewer than six
positive-stock paths are in the money, the fitted policy defaults to
**continue** on that date and counts it in `sparse_dates`. The exact
zero-stock rule still applies. Use more training paths if this matters.
A decision at valuation uses only training results; all other reported
prices use a disjoint counter domain of held-out paths.

The reported standard error and 95% interval are for the held-out cash flows
under the fitted policy on this specific grid. They do not capture policy
suboptimality, variation from re-training, or Heston time-discretization bias.
In expectation a feasible exercise policy is a lower bound for the optimal
discrete stopping rule **on the same simulated model**; a noisy price need
not be below the continuous-model grid benchmark. A zero sampling error
does not demonstrate that a rare payoff has zero value.

`--refine` runs again at twice the target resolution with a distinct seed.
The second row reports the price movement and the standard error of the
difference **conditional on both fitted policies** (the root sum of their
pricing variances). This is a sensitivity check, not a pure discretization-bias
estimate: the fit is retrained, and changes can reflect policy quality as well
as discretization and sampling. Check more seeds, more training paths, or
finer grids when the comparison is material.

## Verification

`test_heston_lsm` fits the actual continuation basis to two synthetic put
states with the same $90 spot and $10 intrinsic value. The independent
Black–Scholes targets are $7.95358 at variance 0.01 and $14.73032 at variance
0.16, so exercise is appropriate only at low variance. The test also
checks full and reduced fitting rank, sparse fallback, time-zero exercise,
held-out stream separation, constant-volatility and expiry-only equivalence,
and native finite-difference comparisons for three irregular exercise panels.

The largest fine-grid MC versus native grid gap in the three panels was
0.01922 per share, about 1.05 held-out standard errors. The example command
uses 66 and 130 actual Heston steps and reports approximately 5.28900 and
5.21178, respectively, a movement of -0.07723 with conditional SE 0.05233.
That does not establish that the observed movement is time-step bias.

`tools/test_heston_bermudan_cli.py` verifies refinement reporting,
repeatability, invalid arguments, and an independent one-decision put with
time-varying deterministic variance. That oracle gives 8.54062 versus
8.50983 on held-out paths (SE 0.02829); the fit correctly reports reduced
rank. The script uses the Python standard library only.


`test_heston_lsm_cash` checks the two-state event values against independent
Heston continuation references. For $108 before a $7 drop, after-drop
continuation at $101 is about $4.37266 at variance 0.005 and $9.74025 at
variance 0.14. Pre-drop exercise takes $8 only in the low-variance case;
after-drop exercise takes neither, since intrinsic falls to $1.
The test also checks absorption with positive and negative rates, expiry-only
cash, invalid schedules, constant-volatility equivalence, and both timing
conventions on multi-event finite-difference panels.
In four grid comparisons with two dividends, the largest price gap was
0.03947 per share, about 1.16 held-out standard errors in that case. The
pre-drop call estimate was 9.40908 versus 6.95409 post-drop on matched
pricing paths. This is an example of a material timing effect, not a
bound on price differences for other contracts.
