# Angled-contour Heston for European options

**Targeted QuantLib port.** The native Fortran engine uses the fixed
alpha = -1/2 form of [QuantLib 1.44's angled-contour
integrand](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/analytichestonengine.cpp)
and its `OptimalCV` selector. It prices the same Heston model, not a new
model. See [attribution and license](../licenses/quantlib-heston-angled.txt).

At log-forward moneyness m = log(F/K), the contour is horizontal unless
`(rho*(v0+kappa*theta*T)-sigma*m)*m < 0`. If this condition holds,
it tilts by 15 degrees with the sign of m. The complex integrand
includes the contour Jacobian. Explicit mode uses a Black control
with the integrated expected variance. Automatic mode uses either the
same control or the asymptotic characteristic-function approximation
and its analytic addback, depending on QuantLib's three strict thresholds.
In particular, exactly T=0.15 is on the Black-control side of the time
threshold. The existing `tail` mode remains a separate real-axis method.

**qf-equity integration.** Native embedded Gauss–Legendre panels share
complex characteristic-function evaluations among strikes with the same
tilt. Adjacent calls and puts at the same strike share the integral and
are recovered by parity from the OTM option, avoiding unnecessary
cancellation. Explicit mode uses the QuantLib coordinate-scale rule as a
panel-sizing input; automatic mode uses a unit scale. Node selection and
stopping criteria are not QuantLib's. The error estimate combines panel
disagreement and the size of recent absolute tail-integral blocks. It
is not a rigorous bound. Unresolved rows, extreme moneyness, or
asymptotic addbacks outside the supported series range go through the
existing EFGL pricer and its fallbacks. Expired or near-deterministic
inputs use the existing Heston strip path. No default routes changed.

## Use

- Fortran: `qf_heston::heston_angled_price` (elemental) or
  `heston_angled_price_strip` (pure); pass `automatic=.true.` for the
  selector. Use the same input conventions and price results as the other
  Heston strip engines.
- Command line:
  `fpm run --profile release heston_cos_strip -- optimal < fixtures/heston_angled_demo.txt`
  or replace `optimal` with `angled`. Older modes keep their output format.
- `tilt` is the selected sign (-1, 0, +1); only rows with
  `contour_accepted=T` received their final price from that contour.
  `asymptotic` identifies the strip's control-variate choice, not the
  fallback path. The header counts rows routed to a fallback.
- Reproduce the benchmark with
  `python tools/check_heston_angled.py /path/to/heston_cos_strip`.
  Python QuantLib 1.44 and SciPy are reference-only dependencies.

## Verification and practical value

The nine test panels include 408 call/put prices per contour mode.
Both modes match QuantLib 1.44 within $2e-11/share over these panels.
The slow-decay panel also checks three calls against an independent
SciPy two-probability inversion. Focused tests verify the positive,
negative and horizontal branches, the exact 0.15 selector boundary,
parity, invalid-row isolation, and the deterministic-variance limit.

On a two-year steep-skew strip of 162 options the automatic contour
had no fallbacks and beat COS, but EFGL was faster. On the 1-year
ordinary strip and the short-dated wings, EFGL or COS was usually the
better choice; the one-day contour still sent 16 of 26 rows to EFGL.
The clearest win was the deliberately slow-decay two-year case:
automatic contour priced all six options without fallback, while
EFGL routed all six onward and COS did not resolve them at the same
requested tolerance. This is a stress-case alternative, not a new
default. See [benchmark data](../benchmarks/heston_angled.json) for
paired timings, accepted tilt counts, fallbacks, and errors.
Verification was on Linux; native Windows was not tested.
