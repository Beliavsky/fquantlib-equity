# Discrete cash dividends under Heston

The [Heston finite-difference pricer](HESTON_FD.md) accepts a full
schedule of cash amounts. This is a **targeted QuantLib dividend-step
port**: the backward stock interpolation follows the multidimensional
[FdmDividendHandler](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/utilities/fdmdividendhandler.cpp).
qf-equity shares its own cash-schedule and zero-stock handling with
the constant-volatility pricer. See `licenses/quantlib-heston-cash.txt`.

```fortran
use qf_equity, only: dp, qf_call, qf_ok
use qf_heston, only: heston_parameters
use qf_heston_fd, only: heston_fd_price, heston_fd_result, &
    cash_dividends, make_cash_dividends
type(cash_dividends) :: cash
type(heston_parameters) :: diffusion
type(heston_fd_result) :: result
integer :: status
call make_cash_dividends([.21_dp,.46_dp,.78_dp], [2._dp,2.6_dp,3._dp], cash, status)
if (status /= qf_ok) error stop 'Bad dividend schedule'
diffusion = heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
result = heston_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,0._dp,diffusion, &
                         american=.true.,dividends=cash)
```

Times are strictly increasing year fractions from valuation, strictly
between valuation and expiry. Cash amounts are in the same units as
spot. A date-based caller can build the same schedule with the existing
`qf_dated_cash:make_dated_cash_dividends` helper. Combine dividends with
the same ex-date before constructing the schedule. A zero-amount
schedule leaves the original price and grid unchanged.

The backward solve lands on each ex-date, leaving instantaneous variance
unchanged while mapping `S_after = max(0,S_before - cash)`. It interpolates
in spot separately at each variance level. Below the positive spot grid,
it interpolates to the absorbing zero-stock value. European continuation
uses the post-drop price. An American option can exercise at the pre-drop
spot or take the mapped post-drop value, which includes post-drop exercise.
This is the continuous American exercise convention approximated on the
time grid, not a broker cutoff or business-day exercise schedule.
An input continuous yield, if nonzero, applies *in addition to* cash.

`time_steps` in the result is the number of actual PDE steps. With
dividends this can exceed the requested count: each interval between
events is refined separately to fit the dates exactly. Absorbing zero
variance is solved deterministically, with zero PDE steps. Rates and
continuous yields are still flat. Bates jumps and date-dependent curves are not part
of this Heston engine. For discrete exercise
schedules see the [exercise guide](STOCHASTIC_VOL_EXERCISE.md).

### Verification

At the 320 / 100 / 300 requested spot / variance / time grid, the
largest absolute differences from QuantLib 1.41 were 0.02373 for 24
European cases and 0.02328 for 24 American cases, with spot 100.
The set covers single and three-event schedules, positive and negative
spot/variance correlation, and both sides of the Feller condition.
The largest differences arose in the high-vol-of-vol three-dividend
case. In that case refining the native grid further reduced the
difference only modestly; the engines use different meshes and
low-stock boundary conventions. Do not interpret these comparisons
as certified prices.

The independent conditional Black calculation checks nine single-event
cases in the constant-volatility limit, including American calls
exercisable immediately before the drop. Its largest difference was
0.000593 at the finer grid. The native tests also check a deterministic
call that is optimal just before the event, an absorbing-zero put
after a large dividend, a schedule against the one-dimensional solver,
and exact no-change behavior for a zero dividend.

### Run

```sh
fpm run --profile release --target heston_fd_vanilla -- --cash < fixtures/heston_fd_cash_inputs.txt
fpm test --target test_heston_cash
```

With `--cash`, append the number of events to each option header and
follow it with that many `time amount` rows. Without the flag, the
original CLI format remains unchanged. The optional comparison tool
`python tools/compare_quantlib_heston_cash.py --jobs 4` uses
QuantLib-Python 1.41 and SciPy. The native tests use pinned fixtures,
so neither package is required for normal builds.
