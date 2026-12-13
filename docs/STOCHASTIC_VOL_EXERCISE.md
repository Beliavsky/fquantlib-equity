# Scheduled exercise under Heston and Bates

This **qf-equity extension** adds optional business-day or explicit
exercise times to both stochastic-volatility grids. It reuses the
existing exercise-schedule type and calendar machinery. No model,
curve, cash schedule, or volatility-clock assumption changes when
you turn on scheduled exercise.

```fortran
use qf_equity, only: dp,qf_call,qf_ok
use qf_dates, only: iso_day,actual_365_fixed
use qf_heston, only: heston_parameters
use qf_heston_fd, only: heston_fd_price,heston_fd_result,exercise_schedule, &
    make_business_day_exercise,cash_dividends,make_cash_dividends
type(exercise_schedule) :: exercise
type(cash_dividends) :: dividends
type(heston_parameters) :: model
type(heston_fd_result) :: result
integer :: value_day,expiry_day,status
real(dp) :: t
value_day = iso_day('2025-01-02')
expiry_day = iso_day('2025-01-31')
t = actual_365_fixed(value_day,expiry_day)
call make_business_day_exercise(value_day,expiry_day,[integer ::],exercise,status)
if (status /= qf_ok) error stop 'Invalid exercise calendar'
call make_cash_dividends([3.75_dp/365],[15._dp],dividends,status)
if (status /= qf_ok) error stop 'Invalid cash dividends'
model = heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
result = heston_fd_price(qf_call,100._dp,96._dp,t,.04_dp,0._dp,model, &
    dividends=dividends,exercise=exercise,spot_steps=320,variance_steps=80,time_steps=220)
```

The business-day constructor lists Monday–Friday decisions at a fixed
time of day consistent with valuation and expiry. Supply holiday or
other closed dates explicitly as Gregorian day numbers; there is no
automatic exchange calendar. It excludes valuation by default; use
`include_valuation=.true.` if immediate exercise is allowed. For exact
intraday timing use `make_exercise_schedule` with strictly increasing
fractional years from valuation. Expiry payoff is always available;
do not put expiry in the exercise schedule.

Supply `exercise=` **instead of** `american=`. Passing both is invalid.
An empty schedule gives the original European price. With neither a
schedule nor an American flag, the default remains European.
`american=.true.` still allows exercise at every numerical step.

## Coincident cash and exercise

By default a scheduled decision that shares a cash-event time is
**after** the stock-price drop, matching qf-equity's constant-volatility
schedule convention. Set `exercise_before_cash=.true.` to make
coincident decisions **before** the drop instead. That switch only
changes coincident events. If exercise and the dividend occur at
distinct intraday times, specify distinct year fractions. The solver
lands on each dividend and decision time and applies the exercise
projection only at allowed times. These are model inputs, not broker
or exchange cutoffs.

The [Bates API](BATES_FD.md) uses the same keywords and schedule helpers.
Scheduling exercise alone does not change either clock. See the
[diffusion clock guide](STOCHASTIC_VOL_CLOCK.md) for the independent option.

## Example and verification

In the synthetic Heston example above, the same call prices at about
**4.064** with continuous exercise, **4.011** with weekday exercise,
and **0.008** if Friday is also declared closed. The unusually large
cash dividend isolates the value of the last exercise opportunity
before the Monday drop; these are not typical market differences.

In the pure-jump Bates regression, exercise only at the drop gives
**5.408** if allowed immediately before, or **3.514** immediately after.
Independent Poisson-count references are **5.415** and **3.512**.
The native tests also verify post-drop put exercise, deterministic
calendar values, nested decision sets, and agreement with the
one-dimensional constant-volatility solver.

The optional QuantLib 1.41 Bermudan comparison covers 24 prices at the
256 / 80 / 240 requested grid. With cash, those reference cases use
the pre-drop convention at coincident exercise. The largest differences
were 0.00041 (Heston without cash), 0.00076 (Heston with cash), 0.00771
(Bates without cash), and 0.00935 (Bates with cash). The Heston and Bates
examples without the new schedule are unchanged from the prior release.

```sh
fpm run --profile release --target heston_fd_vanilla -- --bates --cash < fixtures/bates_fd_exercise_inputs.txt
fpm test --target test_heston_bates_exercise
```

The existing numeric exercise flag stays 0 for European and 1 for
American. Mode 2 is an explicit schedule with post-drop decisions at
coincident cash events; mode 3 uses pre-drop decisions. With 2 or 3,
append the number of scheduled times to the option header, then add
one exercise time per line **after** any cash rows. See the fixture
for multi-option input. Use the Fortran calendar constructor to
generate business-day schedules.

For the independent QuantLib comparison, install QuantLib-Python 1.41
and run `python tools/compare_quantlib_scheduled_sv.py`.
