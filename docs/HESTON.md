# European Heston pricing

This is a **direct port of the Gatheral Fourier pricing core** from QuantLib
1.41's [analytic Heston engine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/analytichestonengine.cpp),
including equivalent stable algebra from its log characteristic function.
The native quadrature and convergence policy are qf-equity code, not a
port of QuantLib's quadrature. The upstream license and copyright notices
are in `licenses/quantlib-heston.txt`. No QuantLib runtime is needed.

The model uses annualized, continuously compounded flat rates and continuous
dividend yields, with year-fraction maturity. The spot variance process is
`dv = kappa*(theta-v)*dt + sigma*sqrt(v)*dW_v`, and `rho` correlates
`dW_v` with the spot-price Brownian increment. The input order is
`v0, kappa, theta, sigma, rho`; `sigma` is vol of vol, not the initial
spot volatility `sqrt(v0)`. The Feller condition is not required.

```fortran
use qf_equity, only: dp, qf_call, qf_ok
use qf_heston, only: heston_parameters, heston_result, heston_price
type(heston_parameters) :: model
type(heston_result) :: result(3)
model = heston_parameters(v0=0.04_dp, kappa=1.5_dp, theta=0.04_dp, sigma=0.30_dp, rho=-0.70_dp)
result = heston_price(qf_call, 100.0_dp, [90.0_dp, 100.0_dp, 110.0_dp], &
                      1.0_dp, 0.03_dp, 0.01_dp, model)
if (all(result%status == qf_ok)) print *, result%price
```

`heston_price` is `pure elemental`, so strikes and other conformable
inputs can be arrays. It returns price, status, estimated absolute price
error and a count of characteristic-function evaluations. This is not a
batch optimization; each element prices independently.

Run the included demo on Windows CMD or a Unix shell:

```sh
fpm run --profile release --target heston_european < fixtures/heston_inputs.txt
```

Input rows are list-directed, with `side=1` for calls and `side=-1` for
puts. See the fixture for the field order.

## Accuracy and limits

- `qf_ok`: quadrature converged or the deterministic result was evaluated
  without quadrature. `qf_expired`: the returned price is intrinsic value.
  `qf_invalid` and `qf_no_convergence`: no usable price (NaN).
- The default tolerance is `1e-10` times the larger discounted notional,
  not a relative tolerance on the option premium. The optional
  `tolerance` accepts `1e-13` through `1e-3`. The reported error is a
  quadrature diagnostic, not a certified bound. Very small wing values
  can round to zero and should not be used to infer implied volatilities.
- 8- and 16-point Gauss–Legendre panels are compared, with bounded retries
  at a smaller panel width. The integral is truncated only after two
  successive dyadically growing blocks have small integrated characteristic-
  function magnitude. Slow decay or sharp near-origin structure can exhaust
  the budget; the pricer returns a failure status rather than a silent guess.
- `sigma=0` uses the Black formula with exact integrated mean-reverting
  variance. The model also handles absorbing zero variance. Exact perfect
  correlation, positive vol of vol below `1e-20`, and nonfinite inputs are
  not supported. Numerical input bounds are documented in `qf_heston.f90`.
- No Greeks, early exercise, dated curves, or cash
  dividends in the scalar pricing API. Existing pricing defaults are unchanged.

For shared-strike pricing and fitting multiple expiries, see the [calibration guide](HESTON_CALIBRATION.md).

For the optional independent comparison use QuantLib-Python 1.41 and run
`python tools/compare_quantlib_heston.py`. The comparison uses both Gatheral
and AngledContour with exp-sinh quadrature.

The 588-case comparison spans 7 days to 5 years, 55% to 175% strike/spot,
both option sides, both signs of correlation, and examples that violate
the Feller condition. Maximum price differences were `2.42e-7` vs
Gatheral and `1.50e-13` vs AngledContour. The largest differences vs
Gatheral occurred at very small vol of vol, where the source's direct
formula is sensitive to cancellation. Some difficult cases use roughly
400,000 characteristic-function evaluations; this is a correctness-first
reference pricer, not a calibration-speed benchmark. The default Fortran
tests include 56 pinned reference prices and deterministic/expiry checks.

For an opt-in second numerical method, see [Fourier-cosine Heston](HESTON_COS.md).
