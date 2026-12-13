# Weekend diffusion clocks under Heston and Bates

This is a **qf-equity extension**, not a QuantLib port. The
Heston and Bates finite-difference pricers accept the same optional
`variance_clock=` type already used by the constant-volatility engine.
Without a clock, the current behavior is unchanged. An explicit
unit-weight clock also preserves the original price and grid.

## What the clock changes

The multiplier `w(t)` is positive and piecewise constant in calendar
time. It runs the *whole Heston diffusion* at a changed speed. In a
calendar-time SDE it multiplies both the CIR variance drift and the
instantaneous equity variance by `w`, and both Brownian amplitudes by
`sqrt(w)`. Correlation is unchanged, so the mixed derivative also
scales by `w`. The log-equity diffusion correction is
`-0.5*w*v`. Risk-free discounting, continuous dividend carry, cash
ex-dates, allowed exercise times, and the Bates jump intensity and drift
compensation remain on **calendar time**. This clock is not a claim
that investors face no jump risk over weekends.

The grid lands on every clock knot, exercise decision and cash event.
Clock breaks do not, by themselves, grant exercise rights. The
integrated clock time sets the diffusion domain, but the PDE steps
still advance by calendar time.

```fortran
use qf_equity, only: dp, qf_ok
use qf_dates, only: iso_day
use qf_heston_fd, only: variance_path,make_day_variance_clock
type(variance_path) :: clock
integer :: status,value_day,expiry_day
value_day=iso_day('2025-01-02')
expiry_day=iso_day('2025-01-31')
call make_day_variance_clock(value_day,expiry_day,[integer ::],.25_dp,clock,status,keep_total=.true.)
if (status /= qf_ok) error stop 'Invalid clock'
! Pass variance_clock=clock to heston_fd_price or bates_fd_price.
```

The constructor gives closed days 25% of the relative speed of open
days in this example. `keep_total=.true.` rescales both weights so the
total diffusion time equals calendar maturity. Omit it for a smaller
total clock instead. The caller supplies holidays/closures, and the
default observation time is 16:00 with weight changes at civil midnight.
For arbitrary intervals, construct `variance_path(ends,weights)` with
strictly increasing year-fraction ends and final end exactly equal to
the option maturity. Weights must be finite and positive, and this
engine limits integrated diffusion time to 10 years. A process trapped
at zero variance is unaffected by the diffusion clock.

## Isolating the two effects

```sh
fpm run --profile release --target sv_clock_benchmark
fpm run --profile release --target sv_clock_benchmark -- --fine
```

This synthetic call uses the same $15 cash dividend, calendar rates
and expiry in every row. Only the exercise rule and diffusion clock
vary. On the finer grid (480 spot, 120 variance, 360 target time
intervals):

| Model | Exercise | Uniform clock | Slower weekends, same total |
| --- | --- | ---: | ---: |
| Heston | Continuous | 4.06378 | 4.04939 |
| Heston | Weekday only | 4.01057 | 4.01076 |
| Bates | Continuous | 4.13988 | 4.12576 |
| Bates | Weekday only | 4.03109 | 4.03131 |

Slowing weekend diffusion moved the continuous-exercise prices by
about 1.4 cents in this example, but the weekday-exercise prices by
about 0.02 cents. With uniform diffusion, restricting exercise to
weekdays lowered the values by about 5.3 cents (Heston) and 10.9 cents
(Bates). The coarse-to-fine changes in the eight prices were at most
0.00014. These are example-specific sensitivities, not estimates of
real weekend variance or typical market premia.

## Checks

For a European option with no cash events, changing the timing but
not the total diffusion time leaves the exact Heston price invariant
when the calendar carry and discount are held fixed. With Bates,
calendar jump exposure must also stay fixed. The native tests compare
the grids against analytic Heston and Bates prices; for a non-unit
total clock the analytic comparison rescales rates/yields and jump
intensity so the calendar exposure is preserved. Tests also check
calendar put–call parity, pure-jump invariance, the constant-variance
limit against the one-dimensional engine, coincident exercise and
cash/clock knots, and the four-way weekday comparison.

```sh
fpm test --target test_sv_variance_clock
```
