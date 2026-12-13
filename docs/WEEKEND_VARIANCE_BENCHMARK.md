# Weekend and holiday variance sensitivity

**qf-equity extension, not a QuantLib port.** The original comparison
used one unit of variance per calendar day. In this follow-up, only
diffusion rates change. Interest accrual, continuous carry, cash dates,
and exercise rules still use calendar time.

The 12 synthetic contracts in the [daily-exercise benchmark](DAILY_EXERCISE_BENCHMARK.md)
are each priced five ways: one unit-weight control, and closed-day
weights 0.25 and 0.10 under both these conventions:

1. **Same weekday volatility:** weekday variance per unit of time is
   unchanged. Lower weekend/holiday variance reduces total variance.
2. **Same total variance:** weights are scaled so total variance at
   expiration equals the unit-weight case. This changes when, but not
   how much, variance accrues. A no-cash European option under this
   model has the same exact price under this normalization.

A 0.25 weight means **25% of the variance rate** (50% of the
volatility) of an open civil day. The time between two civil midnights
on a closed day gets that weight; weekday hours outside the session
still count as weekday hours. The benchmark assumes ordinary 24-hour
days, a 16:00 valuation and expiry clock, and explicit closures from
the fixture. It is not an estimate of actual weekend variance, nor does
it calibrate to market data or encode intraday or half-day effects.

## Results

Each pair compares continuous exercise and a daily schedule on an
identical fine FD grid, with the same cash, exercise, curve and variance
knots. The table gives **continuous minus daily** in dollars per share.

| Synthetic case | Unit weight | 0.25 same weekday vol | 0.25 same total var | 0.10 same weekday vol | 0.10 same total var |
|---|---:|---:|---:|---:|---:|
| Deep put, long weekend, after cutoff | .05469 | .05478 | .05472 | .05478 | .05473 |
| Near-strike put, long weekend, after cutoff | .00350 | .00250 | .00202 | .00234 | .00182 |
| Monday ex-dividend call, after cutoff | 1.96403 | 1.96759 | 1.96416 | 1.96785 | 1.96421 |
| Monday ex-dividend call, same-day decision available | .03738 | .03738 | .03738 | .03738 | .03738 |
| Long-weekend ex-dividend call, after cutoff | .74609 | .82887 | .70577 | .85376 | .69267 |
| Long-weekend ex-dividend call, same-day decision available | .13263 | .05796 | .09045 | .05270 | .07667 |

- The deep put is primarily a carry/discounting example: exercise
  restriction delays receipt of the strike and the gap barely changes.
- The near-strike case is more sensitive in percentage terms, but
  changes by less than two tenths of a cent per share here.
- The Monday ex-dividend cutoff effect remains roughly $1.96 to $1.97
  after the last eligible decision, versus about four cents with that
  decision available. A slower variance clock does not restore the
  lost exercise opportunity.
- The holiday call shows why total variance must be controlled:
  lowering the weekday-fixed clock *increased* the restricted-exercise
  gap when the decision had already passed, while redistributing the
  same total variance *reduced* it. Both are scenario results, not
  observed market spreads.

The 60 runs compare 1024×1536 and 2048×3072 nominal grids. The largest
coarse-to-fine change in the price gap was 3.08e-5. All 12 unit-weight
rows reproduced every numeric field of the prior benchmark. Analytic
European checks verify that rates and carry stay on calendar time;
independent Gaussian quadrature checks two one-decision Bermudan prices
with exactly equal total variance but different variance allocations. The
refined-grid discrepancies were below 1.0e-4 per share in these checks.

## Use the optional clock

```fortran
use qf_equity, only: dp
use qf_dates, only: iso_day
use qf_variance_clock, only: variance_path, make_day_variance_clock
type(variance_path) :: clock
integer :: status

call make_day_variance_clock(iso_day('2026-07-02'),iso_day('2026-07-07'), &
    [iso_day('2026-07-03')],.25_dp,clock,status,keep_total=.true.)
! After checking status, pass variance_clock=clock to finite_difference_price.
```

`keep_total` defaults to false; `clock_hour` defaults to 16. The
helper excludes weekends from the *open-day variance weight* and uses
caller-supplied holidays. It does not alter or manufacture an exercise
schedule. Alternatively supply a `variance_path` directly, with
strictly increasing calendar-time `ends` ending at maturity and one
strictly positive `weights` value per interval. The FD solver uses
`vol * sqrt(weight)` locally while retaining the same rate and yield.
Zero-weight intervals are not supported; deterministic zero volatility
as the base input still works. No changes to the QdFp, IV, or
quote-chain interfaces are included.

```sh
fpm run daily_exercise_benchmark --profile release > daily.csv
fpm run weekend_variance_benchmark --profile release > weekend.csv
python tools/check_weekend_variance_benchmark.py daily.csv weekend.csv
python tools/check_variance_clock_integrals.py
fpm test test_variance_clock --profile release
```
