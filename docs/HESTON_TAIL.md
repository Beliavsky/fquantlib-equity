# Heston asymptotic tail correction

Targeted port of QuantLib 1.44's
[`AnalyticHestonEngine::AsymptoticChF`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/analytichestonengine.cpp#L365-L444)
for European vanilla options in constant-parameter Heston. This is a different
quadrature method for the same model. No jumps, stochastic rates or early
exercise. See [the upstream notice](../licenses/quantlib-heston-tail.txt).

Use the pure elemental `heston_tail_price` or the pure
`heston_tail_price_strip` in `qf_heston`. The latter prices mixed calls and
puts at a common expiry with one set of transform evaluations:

```fortran
call heston_tail_price_strip(side, spot, strikes, years, rate, dividend_yield, model, &
                            results, evaluations, fallbacks, tolerance=1.e-9_dp)
```

The strip total counts shared characteristic-function evaluations plus
work on rows sent to the existing Fourier pricer. Per-row counts are zero
when the quadrature is shared. The tolerance is a fraction of the larger
discounted forward or strike notional. The default is 1e-9. Price/error
fields are in currency per share. Existing Heston, COS and calibration
entry points have no new routing; `heston_cos_strip` still defaults to COS.

```sh
fpm run --profile release heston_cos_strip -- tail < fixtures/heston_cos_strip.txt
fpm test --profile release test_heston_tail
# Independent developer comparison needs QuantLib-Python 1.44 and SciPy:
python tools/check_heston_tail.py PATH_TO_HESTON_COS_STRIP
```

The port uses QuantLib's exponential asymptote and analytic complex Si/Ci
add-back on the real integration contour (`alpha = -1/2`). Unlike the
strike-dependent QuantLib contour, this permits shared transform nodes.
The native integration uses paired 8/16-point panels, narrower panels near
zero, and successive absolute residual envelopes to estimate truncation.
The error estimate is a convergence diagnostic, not a certified error bound.
The OTM time value is checked before restoring intrinsic value by parity.
The Si/Ci series is restricted to the small/moderate complex argument regime.

Rows outside the implemented coefficient limits, maturities under .15 years,
unresolved wings, and integration failures use the unchanged Fourier strip
path. Expiry and zero stochastic variance use the existing exact-limit path.
QuantLib's automatic selection rule is not used for routing. On the original
steep benchmark it would choose `AngledContour`, not `AsymptoticChF`; the
benchmark calls both explicitly as reference methods.

## Linux results

These are median optimized native CPU times per strip, alternating method
order, with the same 1e-9 normalized price tolerance. They are not native
Windows results or timings against QuantLib. See the
[full benchmark](../benchmarks/heston_tail.json) for results by case.

- **Original two-year steep strip, 162 calls and puts:** tail 5.62 ms;
  existing Fourier 52.36 ms; COS including fallback 55.73 ms. The tail
  method priced every row without fallback, used 6,120 transform evaluations
  versus 49,424 for Fourier and matched the QuantLib references within
  $0.00000000000005 per share.
- **Ordinary 122-contract one-year strip:** tail 2.48 ms vs COS 0.17 ms.
  Including the other panels, a broad switch is not justified. Leave COS
  and the existing Fourier route as they are.
- **Slow-decay stress witness, three strikes and both option sides:** all
  six native prices agree with forced QuantLib tail correction and the
  optimal engine to about 8e-15 per share. The three calls also match
  independently integrated, *uncorrected* Heston probabilities within
  9e-14 per share. The $130 strike call costs approximately $0.01755611524.
