# Shared-path European calendar spreads

This is a **qf-equity extension**, not a new QuantLib port.
A Heston or Bates position can have calls and puts with different
expiries. One simulation reaches the sorted union of all leg
expiries. Each leg pays at its own expiry and uses its own discount
factor. The total standard error comes from the signed sum of
discounted cash flows on each path, not from adding per-leg
variances as if they were independent. Leg results remain in input
order. Repeated expiries share one simulated stock state.

```sh
fpm run --profile release --target sv_european_calendar -- 100 .03 .012 .0484 1 .0484 0 -.6 --leg=C:100:.25:-1 --leg=C:100:.75:1 --paths=262144 --seed=54
```

The positional fields are spot, rate, dividend yield, initial
variance, mean reversion, long-run variance, vol-of-vol, and
spot/variance correlation. Give each leg as
`--leg=RIGHT:STRIKE:EXPIRY:QUANTITY`. Negative quantities are
short. Omit `--bates=INTENSITY:LOG_MEAN:LOG_SD` for Heston.
Optional inputs are `--paths`, `--steps`, and `--seed`.
Dated mode uses `--valuation-date` and ISO expiries, with the
same optional rate and dividend-yield curve CSV flags and
extrapolation controls as the other Monte Carlo commands. Curves
must cover the latest expiry.

The pure Fortran functions `heston_european_mc_calendar` and
`bates_european_mc_calendar` in `qf_sv_mc_calendar` take arrays
of rights, strikes, expiries (year fractions), and signed quantities,
and return one value and error bar per leg plus a position total.
Optional `rate_path=` and `yield_path=` must end at the latest
expiry. All legs share one underlying and model. Invalid inputs
reject the whole position. The first version does not include
cash dividends, early exercise, or a stock control variate.

The simulator uses the same QE-martingale diffusion and compensated
Bates jumps as the single-expiry engines. It uses one independent
aggregate jump per interval between expiry dates, not one for the
whole horizon. With deterministic variance, the diffusion uses one
exact integrated-variance step per interval. Sampling error does
not include QE time-discretization error. Leg and total estimates
use the shared grid and do not promise seeded equality to separate
one-expiry calls.

## Verification

The native test compares the constant-volatility case with a
Black–Scholes calculation that integrates the joint payoff moment
by conditioning on the stock at the first expiry. It also checks
a Bates pure-jump position against two exact independent Poisson
sums, zero intensity against Heston, equality of duplicate expiries,
and deterministic discounting and carry at different maturities.
The CLI test checks ISO expiries, date ordering, curves, and invalid
inputs using Python's standard library.

With 262,144 paths, the Black–Scholes reference for the command above
was 3.56344457 and the simulated price was 3.55598614. The paired
standard error was 0.02165999 versus an independent-reference
0.02166708. Pretending the legs were independent gave 0.02840502.
The pure-jump example gave a paired standard error of 0.01711701
versus 0.01711322 from exact Poisson enumeration.
Three separately checked stochastic-variance Bates marginal prices
at 0.25, 0.50 and 0.75 years were within 0.87 Monte Carlo standard
errors of the analytic Bates pricer.

The API takes at most 4,096 legs and applies explicit path, diffusion
step and payoff-work limits. A numerical failure invalidates the
result instead of silently dropping paths.
