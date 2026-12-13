# Choi European cash-dividend pricing

Targeted Fortran adaptation of QuantLib 1.44's
[CashDividendEuropeanEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/cashdividendeuropeanengine.cpp)
and its [Choi basket conditioning](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/basket/choibasketengine.cpp).
This is a European pricer, not a new volatility model or an early-exercise
engine. Existing finite-difference defaults are unchanged.

## Use

```sh
fpm run --profile release cash_dividend_choi < fixtures/cash_dividend_choi_floor.txt
fpm run --profile release cash_choi_strip_benchmark
```

Panel input: `CASES EFFORT NODE_BUDGET` on the first line. For each case,
`SIDE MODEL SPOT STRIKE YEARS RATE YIELD VOL CASH_COUNT`, then one
`TIME AMOUNT` row per cash payment. SIDE is 1 for call or −1 for put.
MODEL is 0 for signed spot (the QuantLib convention), 1 for escrow, or 2
for spot floored at zero. Rates, yields and volatility
are decimals; time is in years. Default QuantLib-style controls are effort
10 and 2,000 nodes. The CLI reports price, integration nodes and numeric
status. The native Fortran entry points are pure `prepare_choi_cash` and pure
elemental `cash_dividend_choi_price`; prepare once and price both sides of a
strike strip. The implementation requires no Python, C++ or BLAS at runtime.

## Method and scope

With spot dividends, apply the Healy stock-numeraire transformation to turn
the discounted European call into a put on a positive weighted basket of
correlated lognormal terms. The terms are the future cash payments and
strike, carried back at the risk-free rate minus continuous yield; their
log covariances use the earlier of the two dates. The native implementation
uses Choi's conditional monotone basket root, an eigenfactorization of the
residual covariance, product Gauss–Hermite quadrature and the forward
control variate. A small symmetric Jacobi eigensolver replaces generic
Cholesky/SVD machinery. Derive the stock put by parity. The escrowed case is
an analytic Black calculation on the dividend-adjusted risky spot.

This version supports flat funding, continuous yield and volatility;
nonnegative fixed dividends; and up to eight distinct future cash dates.
It sorts and merges equal dates, ignores payments after expiry, subtracts
valuation-day cash immediately, and uses **post-dividend** expiry payoffs.
An expiry-day cash payment is included with the strike. Empty schedules,
zero volatility and one-term baskets take analytic shortcuts. Optional
higher effort and budget can check convergence; a per-axis order limit of
64 applies. The algorithm is not an error-certified adaptive quadrature.

## Optional zero floor (qf-equity extension)

Signed spot remains the default and matches QuantLib. The optional floor
matches the absorbing-zero convention of the native spot-jump FD engine.
This is not an escrow option or support for early exercise.

With nonnegative fixed cash payments, a stock that goes negative without
the floor can never become positive again: between jumps it is multiplied
by a positive factor, and at jumps it can only decrease. Thus the floored
stock is the positive part of signed stock at expiry. Calls read the same
payoff either way; the floored put at strike K is the signed put at K minus
the signed zero-strike put. Put-call parity uses the *floored* discounted
expected stock, i.e. the signed discounted expected stock plus the correction.

The correction is priced after the **last included cash payment** and
scaled to expiry by the remaining continuous-yield discount. For one
future cash event the correction uses a single Black formula. For the
same spot, flat inputs, numerical controls and included cash events,
reuse the correction across strikes and expiries:

```fortran
use qf_cash_choi
! plus qf_put and dp from qf_equity
type(choi_cash_schedule) :: sched
type(choi_cash_floor_cache) :: cache
type(choi_cash_result) :: prices(size(strikes))
! Also declare t, rate, yield, vol, cash_times, cash_amounts, spot and strikes.
sched = prepare_choi_cash(t, rate, yield, vol, cash_times, cash_amounts)
cache = prepare_choi_cash_floor(sched, spot)
prices = cash_dividend_choi_price(sched, qf_put, spot, strikes, &
                                zero_floor=.true., floor_cache=cache)
```

Without a cache, the elemental pricer computes the correction itself.
`choi_cash_floor_correction(sched, spot [, effort, budget, cache])` exposes
the correction; with the cache supplied it reports no new quadrature
nodes. A cache is rejected if a new expiry adds or drops a cash payment,
or if spot, rates, volatility or numerical controls differ. The node
budget is per integration, not per combined price. Floor and escrow
cannot be combined. At zero strike the floor put is exactly zero.
Tiny residuals dominated by subtraction roundoff, and results materially
above the discounted strike, return `qf_no_convergence`, not a clipped
quote. For very small positive strikes, convergence of the *difference*
should be checked; Choi does not provide a certified quadrature error.

The extension was checked on 76 prices against independent risk-neutral
quadrature with stock floored after each jump. Maximum difference on
this panel was $1.04e-7 per share at default settings and $6.9e-13 at
effort 24 with a 12,000-node budget. This includes a two-payment stress
with a negative signed PV forward: the T=1 correction is $13.057898,
so the floored PV forward is $4.012572 rather than -$9.045326. On one
six-put strip, sharing the correction reduced the quadrature node count
from 271 to 246, including cache preparation. Across further expiries
with unchanged cash coverage, the cache needs no new quadrature.

```sh
python tools/check_cash_choi_floor.py PATH_TO_CLI --output benchmarks/cash_choi_floor.json
```

## Verification

- **186 QuantLib 1.44 premiums**, including one, two, four and six dividends,
  spot and escrow, and valuation- or expiry-day cash. Maximum absolute
  difference: **3.38e-10 per share**.
- **24 independent SciPy quadratures** condition on the stock between one or
  two positive dividend jumps under the ordinary risk-neutral measure,
  rather than reusing the Choi basket variables. Maximum absolute difference:
  **2.24e-9** at default effort and **7.49e-12** at the tighter settings, on
  this panel.
- In the four-dividend, 42-option test, the native shared spot-jump FD grid
  (620×660) differed by at most **$0.00175 per share**. The coarse-to-fine FD
  change was up to **$0.00126**. Choi took about **4.6 ms vs. 145 ms** for
  that shared-grid configuration on Linux, roughly 32× faster on this one
  strip. This is not an accuracy-matched speed claim for every schedule.
- Floor stress: spot 65, strike 60, $45 cash at day 180, expiry day 365,
  40% volatility. The one-dividend quadrature put is **$38.84** under signed
  spot and **$38.23** with a floor. The call is **$0.8531** either way.
  The put difference is a model convention, not numerical error.

`tools/check_cash_choi.py` reproduces the QuantLib and quadrature results
(QuantLib 1.44 and SciPy are needed for comparison only). Optional
`--fd ESCROWED_DIVIDEND_EXE` adds a scalar-grid accuracy cross-check.
The dedicated Fortran strip benchmark times the shared FD grid by itself.
