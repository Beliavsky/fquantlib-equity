# Daily Bermudan vs. continuous American exercise

**qf-equity extension, not a QuantLib port.** Standard US equity
options are American under the
[OCC specifications](https://www.theocc.com/clearance-and-settlement/clearing/equity-options-product-specifications).
One fixed decision time per business day is a model of exercise
availability, not a statement of a broker's cutoffs or intraday rules.

## Pricing interface

```fortran
use qf_equity, only: dp, qf_put, qf_ok
use qf_dates, only: iso_day, actual_365_fixed
use qf_fd, only: fd_result, exercise_schedule, make_business_day_exercise, finite_difference_price
implicit none
type(exercise_schedule) :: schedule
type(fd_result) :: daily, continuous
integer :: asof, expiry, status
real(dp) :: t

asof = iso_day('2026-07-02')
expiry = iso_day('2026-07-07')
t = actual_365_fixed(asof,expiry)
call make_business_day_exercise(asof,expiry,[iso_day('2026-07-03')],schedule,status)
if (status /= qf_ok) error stop 'invalid exercise calendar'
daily = finite_difference_price(qf_put,90._dp,100._dp,t,.05_dp,0._dp,.25_dp, &
    1024,1536,concentrated=.true.,exercise=schedule)
continuous = finite_difference_price(qf_put,90._dp,100._dp,t,.05_dp,0._dp,.25_dp, &
    1024,1536,concentrated=.true.,exercise=schedule,american=.true.)
```

- Pass the schedule as `exercise=` and omit `american=` to get
  Bermudan exercise. With no schedule, the old defaults and
  `american=.false.` behavior are unchanged.
- With a schedule, an explicit `american=.true.` selects continuous
  American exercise and `american=.false.` selects European exercise.
  Both keep the extra time nodes so the policies can be compared on the
  same grid, with the same damping restarts.
- `make_exercise_schedule(times,schedule,status)` accepts sorted,
  strictly increasing ACT/365F year fractions from valuation, with up
  to 4096 early dates. The clock starts at 0; include 0 if exercise is
  available at valuation and omit expiry (the terminal payoff is
  automatic). An empty schedule is European.
- `make_business_day_exercise(valuation,expiry,closed,schedule,status)`
  builds one exercise time at the same clock time on each weekday,
  except the ordinal dates in `closed`. It excludes valuation unless
  `include_valuation=.true.` and valuation is an open business day.
  Supply the relevant holidays or use explicit times for half days,
  special cutoffs, and intraday rules.
- The solver propagates continuation between decisions and takes its
  maximum with intrinsic value only at exercise nodes. Curve knots,
  ex-dividend times and exercise times all split the time grid. If a
  decision coincides with a cash jump, it uses the **post-dividend**
  stock price. To model eligibility for an imminent dividend, schedule
  exercise explicitly before the jump. The schedule is not wired into
  the implied-volatility or chain-fitting commands.

## Same-grid benchmark

```sh
fpm run daily_exercise_benchmark --profile release > daily_exercise.csv
python tools/check_daily_exercise_tree.py daily_exercise.csv
```

Twelve **synthetic** scenarios use the same market inputs and matched
grids for both policies. Valuation, scheduled exercise and expiry are
modeled at 16:00, and cash drops at 09:30 on ex-dates. Diffusion uses
calendar time and there is no special intraday or early-close model.
When `include_today=0`, the daily model is after its last decision,
but continuous American can still exercise immediately; that is
intentional. The fixture adds two explicitly chosen closure dates
across separate cases. The comparison spread is **an assumed $0.05
per share**, not an observed market quote.

| Scenario | Exercise today? | American minus daily, $/share | In units of assumed spread |
|---|---|---:|---:|
| Deep ITM put, weekday | No | 0.01370 | 0.27 |
| Deep ITM put, weekend | No | 0.04108 | 0.82 |
| Deep ITM put, long weekend | No | 0.05469 | 1.09 |
| Same long-weekend put | Yes | 0.00000 | 0.00 |
| Near-strike put, long weekend | No | 0.00350 | 0.07 |
| Near-strike put, Thanksgiving | No | 0.00742 | 0.15 |
| No-dividend call | No | 0.00000 | 0.00 |
| Weekday ex-dividend call | No | 0.00999 | 0.20 |
| Monday ex-dividend call | No | 1.96403 | 39.28 |
| Same Monday ex-dividend call | Yes | 0.03738 | 0.75 |
| Long-weekend ex-dividend call | No | 0.74609 | 14.92 |
| Same long-weekend ex-dividend call | Yes | 0.13263 | 2.65 |

Values shown are from 2048 × 3072 nominal space/time steps, versus
1024 × 1536 for the coarser comparison. Event splits increase the
actual number of time steps slightly. The largest observed change in
the **gap** was 1.59e-5. No synthetic scenario had a higher daily
price than continuous.

The $1.96 gap is **not a typical cost of using a continuous-American
model**: the daily scenario assumes the final eligible pre-dividend
decision has already passed, while the continuous model can still
exercise before the cash drop. Allowing Friday's decision reduced
the gap to $0.037 on the same inputs. Keep continuous American as the
default, and use a contract-appropriate schedule where dividend
eligibility or a cutoff is important. Neither version predicts actual
exercise or assignment behavior.

## Other validation

A separate SciPy Gaussian integral prices 16 cases with one pre-expiry
decision, with and without a coincident post-dividend decision. The
maximum difference from the refined Fortran grid was 1.08e-4 per share.
The tests also cover exercise ordering, terminal-only and expiry cases,
a deterministic curve, and a cash jump immediately following an
exercise opportunity. An independent CRR tree compares both exercise
policies on the seven no-cash cases in the daily benchmark.

```sh
python tools/generate_bermudan_fixture.py fixtures/bermudan_one_date_scipy.csv
fpm test test_bermudan_fd --profile release
```

The Fortran package and its test suite use the included reference data
and do not require Python, NumPy or SciPy at runtime.
