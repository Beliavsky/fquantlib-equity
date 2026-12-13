# No-arbitrage SABR vs Hagan on held-out SPXW wings

A **qf-equity benchmark extension**, not a new QuantLib port. Both native
single-expiry fitters are evaluated at strikes they did not see. Defaults in
the pricing and fitting libraries are unchanged.

## Data and split

- [Cboe DataShop Option EOD Summary](https://datashop.cboe.com/option-eod-summary),
  [sample 217](https://datashop.cboe.com/download/sample/217), August 25, 2023.
  The 15:45 Eastern and closing NBBO snapshots are processed separately;
  they are **one trading day**, not independent days. Filter to SPXW series
  with 10 to 220 calendar days to expiry. These are archived quotes, not
  executed trades. A snapshot timestamp does not establish each quote's age.
- The strike split is fixed relative to the underlying bid–ask midpoint in
  that snapshot. Training uses strikes with absolute log-moneyness at most
  .05; test strikes are strictly outside .05 and no further than .20. Test
  below-spot puts and above-spot calls that are also OTM to the inferred
  forward. Keep positive, noncrossed quotes with spread at most half the
  midpoint for the targeted OTM legs. Do not use vendor IVs.
- Discount with the same
  [Treasury par yield proxies](https://home.treasury.gov/resource-center/data-chart-center/interest-rates/TextView?field_tdr_date_value_month=202308&type=daily_treasury_yield_curve)
  as the earlier Cboe replay; these are not fitted zero curves. Use date-only
  ACT/365F and infer each forward as the median central call–put parity
  forward, using central strikes only. No observation from a test strike
  enters the discount, forward, or fit. A test verifies that perturbing the
  withheld premiums leaves the training panel and parity estimate unchanged.
- Fit the same OTM Black midpoint IVs with input-vega weights and fixed beta
  .50; .80 is a sensitivity check, not a parameter tuned to the holdouts.
  Require at least seven usable central IVs and at least two on each side
  of the inferred forward. Pricing uses the native models' own parameter
  bounds. In particular, the Doust fit retains QuantLib's vol-of-vol ceiling
  of .80, while Hagan has a wider range.
- Score **direct premiums**, not model-IV differences. Spread inclusion
  means bid ≤ prediction ≤ ask (1e-8 point arithmetic tolerance).
  Availability is separate: a failed fit or bad price cannot count as inside.
  Paired errors and paired hit rates use only quotes both models price.
  Midpoint RMSE and mean distance outside the spread are reported separately.

## Results

At beta .50, 29 expiries were eligible in each snapshot. Hagan priced all
2,016 and 1,989 holdouts; Doust priced 1,971 and 1,944. The tables below report
only the strike/side pairs both models priced, unless otherwise specified.
RMSE is in SPX index points.

| Snapshot | Common wing quotes | Inside spread, Doust / Hagan | Midpoint RMSE, Doust / Hagan |
|---|---:|---:|---:|
| 15:45 | 1,971 | 32 / 433 (1.6% / 22.0%) | 4.827 / 0.492 |
| Close | 1,944 | 44 / 487 (2.3% / 25.1%) | 4.830 / 0.593 |

None of the common downside puts hit the spread under Doust. The ranking was
the same at beta .80 (15:45: 31 / 539 of 1,982; close: 39 / 650 of 1,989).
Every successful native Doust fit was on a bound. The higher Hagan hit rate
was still only about a quarter, not evidence that it priced the wings well.

### Why the models differed here

An independent SciPy fit using QuantLib 1.44's Hagan formula reproduces the
native wider-bounds scores. Then change **only** Hagan's upper vol-of-vol
bound to .80, leaving the formula, inputs and objective untouched:

| Snapshot | Eligible | Inside, wider / capped Hagan | RMSE, wider / capped Hagan |
|---|---:|---:|---:|
| 15:45 | 2,016 | 443 / 32 | 0.561 / 4.826 |
| Close | 1,989 | 497 / 46 | 0.632 / 4.828 |

All 58 capped Hagan fits landed at .80; every wider-bounds fit chose above
1.0, with median approximately 2.36. Enforcing the other Doust bounds as well
changed the capped results little. This same-formula control shows that the
.80 ceiling reproduces essentially the whole aggregate gap on this sample.
It does not establish that one density is universally better or that a Doust
model evaluated beyond its supplied absorption table would be valid. Do not
relax the constructor bounds on the strength of this one date.

## Reproduce

Build the release executable `noarb_sabr_calibrate` with FPM. Obtain
the original Cboe ZIP from the link above; the script validates its checksum.
The project does not include or redistribute the quote file.

```sh
python tools/benchmark_noarb_sabr_spxw.py 217.zip --exe PATH_TO_EXECUTABLE --output replay.json
python tools/benchmark_noarb_sabr_spxw.py 217.zip --exe PATH_TO_EXECUTABLE --beta .8 --output replay-beta08.json
python tools/test_noarb_sabr_spxw.py
# Optional bound attribution: requires NumPy, SciPy and QuantLib 1.44.
python tools/check_noarb_sabr_spxw_bounds.py 217.zip --output replay-bounds.json
```

The runner uses only the Python standard library. The aggregate reports
include each snapshot and expiry, fit status, dispersion in the training-only
parity forwards, put/call splits, and coverage. If one fit fails, the CLI
still emits the other model's query prices and returns status 2. Failed
columns are unavailable, not prices produced by a fallback.
