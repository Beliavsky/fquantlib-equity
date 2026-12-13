# Conditional quadrature for European futures spreads

An opt-in **qf-equity extension**, not a new QuantLib port. It prices
European puts and calls on two positive jointly lognormal futures under
the same model and dated settlement conventions as Kirk and
Bjerksund–Stensland. Neither fast engine switches methods automatically.
Agreement between approximations is not an accuracy check.

## Fortran API and command line

From `qf_futures_spread` use the pure elemental function
`quadrature_futures_spread(market, vol1, vol2, correlation, side, strike,
absolute_tolerance)` or pure subroutine
`quadrature_futures_spread_strip(market, vol1, vol2, correlation, side,
strike, out, absolute_tolerance)`. The absolute tolerance, in price
units, is optional. The default target is 1e-12 times the discount
factor times max(F1, F2, abs(K)). The strip accepts both option sides
and returns one `quadrature_spread_result` per input row in order.

The result contains `price`, `quadrature_error` (an estimated numerical
integration error, not a certified bound), `omitted_tail_bound` (the
analytical Gaussian-tail price bound), `evaluations` (integrand calls,
not root probes), and `status`. If the estimate plus bound exceeds the
tolerance, `qf_no_convergence` returns the best estimate for inspection.
Analytic cases require no quadrature and return zero integration
diagnostics. Floating-point rounding also limits attainable accuracy.

The date, volatility and payment conventions are described
[in the Kirk documentation](FUTURES_SPREAD.md). Correlations exactly ±1
are supported; negative spread strikes are supported even when F2+K is
nonpositive. For nonanalytic cases each leg's total log standard deviation
must not exceed 6. This remains a positive-futures model, not a method
for negative futures quotes. A past expiry requires a fixing rather
than a price from today's quotes.

```sh
fpm run --profile release futures_spread_quadrature < fixtures/futures_spread_quadrature.txt
fpm run --profile release futures_spread_quadrature -- 2e-13 < fixtures/futures_spread_quadrature.txt
```

The input format is the same as the existing Kirk CLI. The optional
command-line argument is the absolute tolerance.

## Method

For K≥0, condition on the second future's single standard normal shock z.
The first future's conditional forward is a lognormal function of z,
with residual volatility width w1 sqrt((1−rho)(1+rho)). Price the
conditional payoff with the native Black kernel and integrate the
result over z using positive Gauss–Kronrod subintervals. Integrate the
unconditional out-of-the-money side and recover the other by parity.
For K<0, swap legs and option side and negate the strike. This is a
pointwise identity, not an approximation. Zero-strike exchange options,
fixed-leg cases, and deterministic expiry use analytic prices.

The conditional log ratio of the first future to (second future + strike)
is concave in z. A stationary point, when present, separates monotone
intervals. Splitting at crossings of zero and of levels around the
smooth conditional exercise transition captures two disjoint boundary
points even when the exercise pocket is very narrow. The upper bound
on omitted tails comes from bounding a call payoff by the first leg
and a put payoff by the second leg plus strike, then using
Gaussian-shift identities to bound their contributions outside the
integration domain.

## Verification

On 908 synthetic premiums the largest absolute difference against
independent SciPy quadrature was 2.85e-14 per unit, and tightening the
tolerance to 2e-13 changed prices by at most 7.11e-15. Native tests
include rank-one exercise support, signed strikes, parity, missing
fixings and unattainable tolerances. In the synthetic comparison,
a typical stochastic leg took 480 integrand evaluations.

With futures 150/75, strike 75, 1-year widths .15/.30 and discount .97:

| Correlation | Kirk call | Bjerksund–Stensland call | Conditional quadrature |
|---|---:|---:|---:|
| 1−1e-10 | 0.00012313438 | 0.00012313438 | 0.78919054151 |
| 1 | 0 | 0 | 0.78919053445 |

At perfect correlation the spread is quadratic in exp(.15z), and the
call is exercised only between two roots. Just 1e-6 below its maximum
possible spread (about 76.70662756), quadrature still sees a positive
premium of about 3.8293e-10. It returns zero just above the maximum.

```sh
python tools/check_spread_quadrature.py /path/to/futures_spread_quadrature \
  --fast-executable /path/to/futures_spread_compare --json benchmarks/spread_quadrature.json
```

The checker requires SciPy and uses QuantLib through the existing spread
test helpers. The native package does not depend on either.
