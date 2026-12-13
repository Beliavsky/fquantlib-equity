# Longstaff–Schwartz for scheduled exercise

This is a targeted Fortran port of the backward policy fitting and valuation
logic in [QuantLib 1.41's LongstaffSchwartzPathPricer](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/montecarlo/longstaffschwartzpathpricer.hpp).
It is not a port of the RNG, general basis or engine templates. The notice is
in [licenses/quantlib-longstaff-schwartz.txt](../licenses/quantlib-longstaff-schwartz.txt).

## Run it

```sh
fpm run --profile release --target bermudan_lsm -- P 100 100 1 .05 0 .20 .25 .50 .75
```

The arguments are side, spot, strike, expiry in years, continuously compounded
rate, continuous dividend yield, volatility, and optional increasing exercise
times in years **strictly before** expiry. Expiry is always an exercise
opportunity; omitting the early dates prices a European option. Pass zero
explicitly if exercise at valuation is allowed. Fortran callers can use
`make_business_day_exercise` from `qf_exercise` to supply their own holidays
and generate year fractions. Defaults are 32,768 training paths, 131,072
pricing paths and seed 42; use `--train=N`, `--price=N`, or `--seed=N`
to override them.

```fortran
use qf_equity, only: dp,qf_put,qf_ok
use qf_exercise, only: exercise_schedule,make_exercise_schedule
use qf_longstaff_schwartz, only: lsm_result,lsm_bermudan_price
! Declare schedule as exercise_schedule, out as lsm_result, status as integer.
call make_exercise_schedule([.25_dp,.50_dp,.75_dp],schedule,status)
if (status /= qf_ok) error stop 'invalid schedule'
out=lsm_bermudan_price(qf_put,100._dp,100._dp,1._dp,.05_dp,0._dp,.20_dp,schedule)
if (out%status /= qf_ok) error stop 'pricing failed'
```

## Fixed cash dividends

Cash scheduling is a **qf-equity extension**, not a QuantLib translation.
This example lets the holder exercise a call at the pre-dividend spot:

```sh
fpm run --profile release --target bermudan_lsm -- C 108 100 .72 .04 0 .25 .32 --cash=.32:7 --exercise-before-cash
```

Use one `--cash=TIME:AMOUNT` per payment, in increasing order. Times are
year fractions strictly between valuation and expiry; amounts are nonnegative
cash per share. Fortran callers construct the schedule with
`qf_cash:make_cash_dividends(times,amounts,dividends,status)`, then pass
`dividends=dividends` and, for the pre-drop convention,
`exercise_before_cash=.true.` to `lsm_bermudan_price`.
Cash dates alone do not add exercise opportunities. On a coincident date the
default (or `--exercise-after-cash`) uses the **post-drop** spot. The
pre-drop option applies to all coincident decisions for the contract. An
exercise schedule cannot contain both pre- and post-drop decisions on a
single date. The payoff of an exercise on that date uses the specified
side of the jump, but continuation in either convention includes the
jump. Times that differ only by rounding are merged.

Between events the stock follows exact lognormal transitions with constant
rate, continuous yield and volatility. The cash event sends
`S_after = max(0, S_before - cash)`; zero is absorbing. An absorbed put
is a certain payment of the strike, so the policy exercises at the earliest
permitted date if the rate is positive and waits to expiry otherwise.
Zero-amount events do not consume draws or alter the path. Fixed cash
dividends may be combined with a continuous yield, provided both are
intended model inputs.

## Estimator and limitations

On the training paths the exercise decision is fitted backward: regress discounted remaining cash flows on a centered,
scaled quadratic in spot/strike using only positive-spot, in-the-money observations. The
regression uses orthogonalized columns and drops those that cannot be resolved.
With fewer than three eligible observations the fit is zero, as in the
upstream implementation; an eligible path then exercises. Check
`sparse_dates` and `reduced_rank_dates` before trusting that fit. If exercise
at valuation is allowed, that decision also uses training only.

The held-out paths use a different counter domain of the
[Philox2x32-10 generator](https://github.com/DEShawResearch/random123/blob/main/include/Random123/philox.h);
path counts in training do not affect the pricing draws. Use distinct seeds to
repeat the *whole* fit and valuation if policy sensitivity matters. Reported
standard error and the nominal normal 95% interval are for the **fitted policy**,
conditional on training, not for the fully optimal Bermudan value. The value of
a feasible policy is a lower bound in expectation, but the sample price may be
above the true optimum. The interval is not adjusted for suboptimal policy,
and a zero error bar is **not** evidence of zero option value if no sampled
pricing path paid anything. See `positive_payoff_paths`. A deterministic
contract or a policy that exercises at time zero needs no pricing simulation
and reports `pricing_paths=0`.

The engine is a complement to the grid and not a faster vanilla replacement.
This version does not implement curves, stochastic volatility, jumps,
American exercise between dates, or path-dependent payoffs.
Path counts are each between 2 and 2,000,000. A run may store up to 16 million
training decision spots and take up to 40 million event steps per phase. It returns a
nonzero status for invalid inputs, resource failures, or extreme paths beyond
its numerical range, rather than silently capping simulated prices.

## Verification

`test_longstaff_schwartz` compares both sides with Black–Scholes at expiry only,
eight one-decision Gaussian quadrature prices without cash dividends, and two
three-decision prices from our 1D finite-difference engine. It also checks
deterministic and expiry payoffs, time-zero decisions, repeatability and stream
separation, sparse and rank-deficient regressions, and invalid inputs.
`tools/test_bermudan_lsm.py` reconstructs four CLI cases independently with
NumPy's SVD least squares and compares path statistics. NumPy is only used
to verify the engine; it is not a dependency of the Fortran package.

On the native regression fixtures the largest absolute gaps per share were
0.043283 vs. Black–Scholes (2 cases), 0.017331 vs. one-date quadrature (8 cases),
and 0.013501 vs. the native Bermudan grid (2 cases). The reference prices are
not expected to match the Monte Carlo estimate exactly. The two grid
differences were each smaller than one Monte Carlo standard error.
Additionally, `tools/compare_quantlib_bermudan_lsm.py` compares four
three-decision options (two puts and two calls) with QuantLib 1.41's
finite-difference engine. The largest absolute gap was 0.010497 per share
(1.008 standard errors).


The cash tests add four market cases priced by independent Gaussian integration
of the Black–Scholes continuation at the cash date (expiry-only, pre-drop and
post-drop exercise, for 12 comparisons in total). The largest price gap in
these cases is 0.028679 per share. In the first call example the integral gives
12.38708 with a pre-drop decision and 10.73939 with a post-drop decision.
`test_lsm_cash` covers deterministic outcomes, absorbing zero under positive
and negative rates, empty and invalid schedules, and two-cash-event comparisons
with the native finite-difference engine.
For two puts and two calls counted across the pre/post scenarios (two dividends
per case), the largest grid difference was 0.03305 per share. The native
one-dimensional grid uses post-drop exercise; its pre-drop comparison places
the decision 1e-8 years before the cash date. Five no-cash CLI examples were
also checked byte-for-byte against 0.64.0.
