# European Bates pricing

The **normal-jump Bates transform is a direct port** of the
[QuantLib 1.41 `BatesEngine` pricing addition](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/batesengine.cpp).
It uses the existing native Heston Fourier integrator and shared-strike
path. The deterministic-variance Poisson/Black branch and Fortran
interfaces are qf-equity implementations. See `licenses/quantlib-bates.txt`.

Specify the annual Poisson jump intensity `lambda` and the normal mean
`nu` and standard deviation `delta` of each **log** jump. Conditional on
a jump, the spot is multiplied by `exp(J)` for
`J ~ Normal(nu, delta^2)`. Jump sizes and arrivals are independent of
the Heston diffusion. The forward remains `spot*exp((r-q)*T)`. The
transform compensates for the expected spot jump
`exp(nu+delta^2/2)-1`; do not subtract this separately from the input
rate. Rates and dividend yields are continuously compounded and flat
over the option's life.

```fortran
use qf_equity, only: dp, qf_call
use qf_bates, only: heston_parameters, heston_result, bates_jumps, bates_price
type(heston_parameters) :: diffusion
type(bates_jumps) :: jumps
type(heston_result) :: results(3)
diffusion = heston_parameters(.032_dp, 1.4_dp, .045_dp, .55_dp, -.72_dp)
jumps = bates_jumps(intensity=.8_dp, log_mean=-.14_dp, log_stddev=.23_dp)
results = bates_price(qf_call, 100._dp, [80._dp,100._dp,120._dp], &
                      .5_dp, .03_dp, .012_dp, diffusion, jumps)
```

`bates_price` is pure elemental. For larger strips use the pure
`bates_price_strip(side,spot,strike,maturity,rate,dividend_yield,
diffusion,jumps,out,evaluations,fallbacks[,tolerance])`. It shares
frequency work across strikes and both option sides. `evaluations`
is an `integer(int64)` total across the strip; `fallbacks` counts rows
retried with scalar quadrature. Each result also has a status, price
and estimated absolute price error. The default tolerance is `1e-10`
times the larger discounted notional; it is not relative to the
option premium. As with Heston, very small wing values can be
indistinguishable from zero at this tolerance.

- Zero intensity, or a jump size fixed at zero, gives the existing
  Heston result without any jump adjustment.
- With deterministic variance, condition on jump count and sum
  Black prices at the conditional forward and integrated variance.
  The call truncation check uses the **stock-tilted** Poisson tail;
  the put uses the ordinary tail. Both guard price truncation, not
  rounding error.
- Input bounds in this version: annual intensity 0–100,
  `abs(nu) <= 2`, `0 <= delta <= 2`, ordinary mean jump count
  `lambda*T <= 80` and tilted mean count
  `lambda*T*exp(nu+delta^2/2) <= 300`. Heston diffusion bounds are
  unchanged. Zero expiry returns intrinsic value with `qf_expired`;
  invalid or unresolved cases have no finite price.
- No American exercise, cash dividends, or
  time-varying jump parameters. This addition does not make a claim
  about market interpolation accuracy versus eSSVI.

For multi-expiry jump fitting see the [Bates calibration guide](BATES_CALIBRATION.md).

For American exercise and cash dividends, use the separate [Bates grid pricer](BATES_FD.md).

## Reproduce

```sh
fpm run --profile release --target bates_european < fixtures/bates_inputs.txt
fpm test --target test_bates
```

The CLI reads a header `n spot maturity r q v0 kappa theta sigma rho lambda nu delta`
and `n` lines of `side strike`, with side 1 for a call or -1 for a put.
It can read more than one strip per input. Its CSV repeats the diagnostic
strip-wide counters on each row.

Optional: install QuantLib-Python 1.41 and run
`python tools/compare_quantlib_bates.py`. The verification used 504
QuantLib prices (largest absolute difference `1.26e-9` against its
192-node rule), 90 independently summed Poisson/Black prices (largest
difference `3.25e-9`), independent Riccati/Fourier prices, and parity.
The native tests read 48 pinned QuantLib fixtures without Python.
