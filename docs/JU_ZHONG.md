# Ju–Zhong American approximation

**Targeted QuantLib 1.44 port** of
[JuQuadraticApproximationEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/juquadraticengine.cpp).
The method uses the Barone–Adesi–Whaley (BAW) critical price and a quadratic
correction in log spot relative to that boundary. No C++ runtime is required.
As in the upstream algorithm, the value is floored at immediate exercise.
The computation uses the finite zero-rate form of the correction, not
division by a vanishing discount-factor difference.

```fortran
use qf_ju_zhong, only: ju_zhong_price,ju_zhong_strip,ju_zhong_result
use qf_american_approx_iv, only: approx_implied_vol
! All rates and volatilities are decimals; t is a year fraction.
a = ju_zhong_price(side,spot,strike,t,r,q,vol)
call ju_zhong_strip(sides,spot,strikes,t,r,q,vol,results,boundary_solves)
iv = approx_implied_vol(side,spot,strike,t,r,q,quote,quote_tol=.01_dp)
```

The scalar is pure elemental and the mixed-side strip is pure. The result
includes price, delta, gamma, the approximate critical spot, status, branch
and boundary iterations. The strip uses one normalized boundary per side
that needs it, for a **common** expiry, funding rate, continuous dividend
yield and volatility. It neither reorders strikes nor filters invalid rows.
`baw_strip` uses the same sharing convention for the performance comparison.
Fixed cash dividends, delayed exercise, nonflat curves and different vols per
strike are not covered by this strip API.

Exact European branches also work under signed rates when early exercise is
never optimal: for calls, `q<=0` and `q<=r`; for puts, `r<=0` and `r<=q`.
When exercise can matter, negative rates are explicitly unsupported. An
extreme negative-rate call with zero volatility can optimally exercise in
the interior of the time interval, so comparing immediate exercise with
expiry alone is not a safe fallback. At zero volatility in the supported
domain, only the deterministic price is returned. At expiry the payoff is
returned, with NaN spot Greeks at the strike. The boundary field is not
available on deterministic or European paths. Numerical failure is
reported as status; there is no silent fallback to another approximation.

## Implied volatility and benchmarking

The shared pure elemental `approx_implied_vol` defaults to Ju–Zhong and also
accepts `method=approx_baw` or `method=approx_bjerksund`. It uses the same price
bracketing and tolerance across methods, with a default volatility cap of
400% (and a total-standard-deviation limit). A quote at the deterministic
lower bound returns `qf_at_lower` and **no IV**; a range of volatilities may
price there. Outside-bracket, ill-conditioned and numerical failures are
reported separately. The result's `vol_uncertainty` estimates the supplied
price tolerance divided by the local price sensitivity, not a confidence
interval. As with other approximate prices, the solver does not certify
global monotonicity or uniqueness. Different trials in different inversions
generally use different vols and do not benefit from the common-vol strip.

Run `fpm run --profile release american_ju_zhong_benchmark` from the package
directory. The 297 synthetic cases include the prior 272-case panel, 20
seven-day contracts, and five zero-rate or exercise-floor cases. Price errors
use QuantLib 1.44's high-precision QdFp fixed-point reference; the largest
upward adjustment to the exact lower bound was 1.5e-14. IV scores compare
recovered to generating volatility on the **same** 208 informative rows:
fixed-point price sensitivity at least 1 per unit of volatility and a price
at least 0.0001 above its deterministic lower bound. All 297 outcomes are
counted for inversion coverage. This is an approximation comparison on
synthetic cases, not evidence of market fit.

| Method | Price RMSE, all 297 | IV RMSE, 208 common, vol points | IVs returned, all 297 |
|---|---:|---:|---:|
| Ju–Zhong | 0.013399 | 0.1584 | 267 |
| BAW | 0.043476 | 0.4041 | 251 |
| Bjerksund–Stensland | 0.038041 | 0.5045 | 267 |

All three left 30 quotes at their lower bound without an IV. BAW had 16
additional inversion failures, outside the common informative subset. Ju
had a smaller price RMSE both near the BAW exercise boundary (32 contracts)
and in the 20 seven-day cases. It was not best in every contract. On a
100-contract common-vol strip it was about seven times faster than repeated
scalar Ju calls, but slower than **shared-boundary** BAW. Its scalar IV
inversions were also slower. Timing is single-machine Linux CPU time;
the raw snapshot is in
[benchmarks/american_ju_zhong_144.txt](../benchmarks/american_ju_zhong_144.txt).

The port fidelity check compares prices, deltas and gammas against
QuantLib 1.44 on all 297 cases. Regenerate the reference CSV with
`python tools/generate_ju_zhong_fixture.py` and QuantLib 1.44. The checked-in
fixture is all the Fortran build and tests need.
