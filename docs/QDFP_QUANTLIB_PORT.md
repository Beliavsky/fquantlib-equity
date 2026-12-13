# QuantLib accurate fixed-point American pricer

This is a **direct port** of the QuantLib 1.41 accurate pricing core
for Black–Scholes–Merton American calls and puts.

- [QdFpAmericanEngine v1.41](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/qdfpamericanengine.cpp):
  the Auto choice between formulas A and B, one Jacobi–Newton update,
  and four fixed-point updates.
- [QdPlusAmericanEngine v1.41](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/qdplusamericanengine.cpp):
  initial exercise boundary, put–call symmetry, and the early exercise integral.

The two QuantLib sources are by Klaus Spanderen. See
[`licenses/quantlib-qdfp.txt`](../licenses/quantlib-qdfp.txt).
The port uses normalized put coordinates, 14 Chebyshev–Lobatto
boundary samples in square-root time, 25-point Gauss–Legendre
integration within the fixed-point equation, and double-exponential
(tanh–sinh) quadrature for the premium. The native implementation uses
barycentric interpolation with closed-form weights, a guarded bisection
fallback to the same QD+ seed equation, and its own bounded quadrature
convergence test. It does not call QuantLib or Boost.

## Interface

```sh
fpm run american_qdfp -- fixtures/example_american_baw.csv
```

`qdfp_price(side,s,k,t,r,q,vol)` is `pure elemental`; all reals are
`real(dp)`. The CSV uses C/P for side, years for time, and decimals
for rates, yields and volatility. No data files are needed to price
options through the API.

- `price`: American value, floored at immediate exercise.
- `raw_price`: value before that floor, for comparing with the upstream
  engine. Both values retain any positive numerical premium; the floor
  does not force the computed exercise region to equal intrinsic.
- `exercise_boundary`: the current approximate critical spot in
  original units. It is blank in CSV (NaN in Fortran) for European and
  deterministic branches. It is not an exact exercise trigger.
- `status` and `branch`: distinguish fixed point, exact European
  shortcut, and deterministic results. Unavailable prices return a
  diagnostic instead of silently switching engines.

Supported first-pass inputs are positive spot and strike, nonnegative
flat continuously compounded rates and yields, and constant volatility.
Expiry, zero volatility and no-early-exercise cases have dedicated
limits. Numerical guards restrict broad domains (e.g. maximum 100 years,
volatility 5, rates/yields 5, rate × year fraction at most 30, and
nondegenerate standard deviation in [1e-7, 10]); an admissible input can
still report nonconvergence. Negative rates/yields, cash dividends,
dated curves, Greeks, implied volatility, and other QdFp presets are
outside this entry point. No existing pricing default changes.

## Verification

- All 272 original benchmark contracts match the QuantLib 1.41
  accurate preset within 7.4e-11 in price units before applying the floor.
- Added 48 probes covering 12 call/put markets, including equal rates and
  yields and unequal rates on either side of the Auto threshold.
  These are placed at ±0.5% and ±1.5% around a high-precision QuantLib
  **price-observable** 2e-5 premium crossing, independently of the native
  boundary. All 48 fall on the expected side of the native approximate
  boundary; prices match QuantLib accurate within 6.3e-10.
- The tests also cover put–call symmetry and original boundary units,
  an independent finite-difference comparison on 12 probes (largest
  difference 1.22e-4), analytic
  European limits, expiry, an interior deterministic optimum,
  rejection of unsupported inputs, and elemental array calls.
- A separate 500-case synthetic stress sample (varied strikes, spots,
  maturities, rates and yields, including near-equal rates) matched
  QuantLib’s prices after the exercise floor within 4.3e-9.

Reference tolerances test translation parity, not pricing error against
the true solution. See [the benchmark](AMERICAN_QDFP_BENCHMARK.md) for
observed differences against high precision and refined finite
differences on the original panel.

Regenerate the new fixture with the QuantLib Python 1.41 bindings and
rerun the CLI check independently of those bindings:

```sh
python tools/generate_qdfp_boundary_fixture.py fixtures/american_qdfp_boundary_quantlib_141.csv
python tools/test_american_qdfp.py --profile release
```
