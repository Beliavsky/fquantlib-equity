# Rough Heston Padé

This is a **targeted QuantLib 1.44 port** of its
[(3,3) rational approximation](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/analyticroughhestonengine.cpp)
to the fractional Riccati solution, using the Gatheral–Radoičić short- and
long-time matching conditions. It uses linear work in the number of time
steps per Fourier node, compared with quadratic work for fractional Adams.
The Fourier integration and discrete Riemann–Liouville integration are shared
with the reference path. The port is European-only.

## Use

Adams remains the default. Add `method=rough_heston_pade` to
`rough_heston_price` or `rough_heston_price_strip` for the fast approximation.
Otherwise the existing API and 512-step default are unchanged.
A singular coefficient system, sampled near pole, invalid Fourier contour
value or individual price-bounds failure triggers a **whole-strip** Adams
retry by default. It never mixes models across the call/put strip.
Set `adams_fallback=.false.` to return the raw Padé statuses.
The log-characteristic function accepts the same method selector but does
not silently retry: a failed transform returns complex NaN.

Price-strip diagnostics report `method_used`, `used_adams_fallback`,
`discarded_pade_evaluations`, and total `characteristic_evaluations`.
They make the retry and its work visible. Fallback is a numerical guard,
not a guarantee of accuracy: an in-bounds Padé price can differ economically
from Adams. Use Adams for final price checks and for near-classical (H=1/2)
parameters or other regimes where the approximation has not been tested.

```text
fpm run --profile release rough_heston_pade_demo
fpm test --profile release test_rough_heston_pade
```

## Verification, not calibration

Five parameter sets, six expiries from 7 to 730 days, and seven strikes with
both calls and puts make 420 requests. The raw engine returned 386 bounded
prices, all within 1.26e-12 per share of QuantLib 1.44 Padé at the same grid
settings. The fallback recovered 32 of 34 rejected requests; two also failed
the Adams checks. The whole-strip retry was used in 13 of 30 deliberately
broad strips. Deep short-dated wings can fall near the numerical floor;
rejection is not necessarily evidence of an unstable Riccati transform.

Against 1024-step Adams, the largest gap among comparable cases was $0.00703
per share at 7–30 days for strikes 97–103 on spot 100, $0.00376 for the short
wings, and $0.1303 overall (two-year ATM, classical (H=1/2) limit). These
are finite-grid results for the stated panel, not general error bounds.
Same-grid **raw** Padé was about 12× faster in median CPU time for tested strips
with any usable raw prices, excluding the cost of retries. There is no speed
claim for the guarded workflow when many strips retry.

The aggregate results are in `benchmarks/rough_heston_pade_quantlib_1_44.json`.
To rerun them, build `tools/rough_heston_pade_grid.f90` using the same module
list as in [Rough Heston](ROUGH_HESTON.md), then run
`python tools/compare_quantlib_rough_heston_pade.py path-to-grid-executable`
with QuantLib 1.44 installed. Timing is machine-dependent. No real quote
calibration or out-of-sample pricing claims are included here.
