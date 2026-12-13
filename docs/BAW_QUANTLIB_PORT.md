# Barone–Adesi–Whaley: direct QuantLib port

`qf_baw%baw_price` adapts the numerical core of
[QuantLib v1.41](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/baroneadesiwhaleyengine.cpp):
the asymptotic seed, finite-maturity exponent, Newton exercise-boundary
equation, and continuation premium for American calls and puts. See
`licenses/quantlib-baw.txt` for the original notices and terms. The
Fortran API is pure elemental and returns a price, status, branch,
boundary (when defined), and Newton iteration count.

The port uses strike-normalized coordinates, the existing Fortran Black
formula, a roundoff-safe quadratic root, and the upstream relative
boundary tolerance of 1e-6. The iteration limit is 100. Invalid input
or a failed solve does not silently fall back to another pricer.
Negative risk-free rates are excluded in this version. Inputs specify
flat rates and continuous dividend yields; there are no discrete
dividends, yield curves, Greeks, or IVs in the BAW interface.

The wrapper handles three limits separately from the iterative port:
an expired contract gets its payoff; zero volatility uses the existing
exact deterministic American routine (including an optimum before
maturity when appropriate); an American put at a zero discount rate
and nonnegative continuous dividend yield uses the European limit.
If early exercise might matter and positive variance is below machine
epsilon, the wrapper reports `variance_too_small`. Those cases are not
counted as price matches to QuantLib 1.41.

## Validation and approximation error are different

| Check | Linux release build |
| --- | ---: |
| Absolute max difference vs. QuantLib 1.41 on 272 cases | 5.69e-14 |
| RMSE vs. 1024 × 1536 finite differences | 0.03730 |
| Largest absolute difference vs. that FD grid | 0.21877 |
| Largest case, rechecked on 2048 × 3072 FD | 0.21839 |
| Max difference on 32 near-boundary cases vs. fine FD | 0.04481 |
| Largest FD refinement shift among those 32 cases | 0.0000811 |

Prices use strike 100. The largest-error case was a two-year put with
spot 70, rate 4%, continuous yield 9%, and volatility 30%. Its FD price
shifted by about 0.00038 on refinement, much less than the approximation
error. The 32 exercise-boundary probes use spots within 1.5% of the
switching level found independently in QuantLib's engine. The FD prices
are numerical benchmarks, not exact values or error bounds.

The same release-build CPU timing was about **0.45 μs** per BAW price
versus **1.57 ms** per call to the existing **320 × 480** finite-difference
engine, which also computes delta and gamma. Both loops used the same
cases, with parsing and printing outside the timed regions. That speed
ratio is specific to this compiler, machine, and grid size; BAW is a
fast approximation, not a replacement for a converged grid.

## Reproduce

```sh
fpm run american_baw --profile release -- fixtures/example_american_baw.csv
fpm test test_baw --profile release
fpm run baw_benchmark --profile release
```

The native tests use the shipped synthetic QuantLib price fixture.
To regenerate it with QuantLib Python 1.41:

```sh
python tools/generate_baw_fixture.py fixtures/baw_quantlib_141.csv
```
