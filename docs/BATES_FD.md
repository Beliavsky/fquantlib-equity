# European and American Bates grid pricing

`qf_bates_fd:bates_fd_price` prices European and American calls and
puts with Heston stochastic variance, independent normal log jumps,
flat rates and continuous yields, and optional scheduled cash dividends.
The compensated nonlocal operator is a **targeted port** of QuantLib's
[FdmBatesOp](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/operators/fdmbatesop.cpp),
not a port of the entire QuantLib engine. It reuses the Heston
Hundsdorfer–Verwer solver and the cash-dividend schedule.
See `licenses/quantlib-bates-fd.txt`.

```fortran
use qf_equity, only: dp,qf_put
use qf_bates_fd, only: bates_fd_price,bates_jumps,heston_parameters,heston_fd_result
type(heston_parameters) :: diffusion
type(bates_jumps) :: jumps
type(heston_fd_result) :: price
diffusion = heston_parameters(.04_dp,2._dp,.04_dp,.25_dp,-.5_dp)
jumps = bates_jumps(.2_dp,-.5_dp,.4_dp)
price = bates_fd_price(qf_put,100._dp,100._dp,.5_dp,.03_dp,0._dp,diffusion,jumps,american=.true.)
```

`bates_fd_price` is pure elemental. After `jumps`, the optional
arguments match `heston_fd_price`, with an additional `jump_order`:
16, 32 (default), or 64 normal quadrature nodes. Fixed (zero-deviation)
jumps use one node exactly. Zero intensity or zero return jump size
recovers the original Heston pricer. The Heston and Fourier Bates
interfaces and defaults are unchanged.

The local log-spot drift subtracts the expected jump return exactly
once. The jump integral is explicit in both stages of the ADI scheme;
the two directional solves are unchanged. The integration weights are
precomputed and use **linear interpolation in spot**, as opposed to
QuantLib's log-spot interpolation, so constants and stock are preserved
by the interpolant. Linear stock extrapolation supplies the tails.
The spot domain accounts for the jump law. The time mesh also keeps
intensity times time step no greater than 0.15. Check domain, quadrature,
space and time refinement separately on difficult contracts.

At a cash event the same pre-drop exercise projection used by the
[Heston cash pricer](HESTON_CASH_DIVIDENDS.md) applies. Cash dividends
are deterministic amounts and do not change instantaneous variance.
Jump intensity is annual; `log_stddev` is a standard deviation, not a
variance. In addition to the Heston grid's input limits, this engine
requires intensity up to 20, `intensity*T <= 12`, absolute log mean
up to 1.5, and log standard deviation up to 1.5. Extreme domains can
return no usable price. There is no time-varying jump intensity
or new calibration. See the [schedule guide](STOCHASTIC_VOL_EXERCISE.md)
for business-day decisions.

## Verification

At 256 spot, 72 variance, and 200 requested time intervals with
32 jump nodes, the optional QuantLib 1.41 comparison gave these
absolute differences in price units (spot 100):

| Case | Count | Maximum difference |
| --- | ---: | ---: |
| European, no cash (analytic Bates) | 18 | 0.00126 |
| American, no cash (FD Bates) | 18 | 0.01475 |
| European with cash (FD Bates) | 12 | 0.00280 |
| American with cash (FD Bates) | 12 | 0.00460 |

The largest difference occurred on a 45-day out-of-the-money American
put. Moving to 64 jump nodes and 384/100/320 intervals left a similar
difference on that case; these are cross-engine differences, not
certified errors. Three separate American puts from
[Salmi, Toivanen and von Sydow, Table 2](https://jyx.jyu.fi/bitstreams/3583a6aa-b683-4bdb-a12e-f3ddfe493d15/download#page=13)
agreed within 0.00174 on a 256/80/220 grid with 32 jump nodes.

The native tests check the constant and stock invariants of the jump
operator, exact no-jump Heston reduction, and an independent pure-jump
one-dividend case. The latter has a European price of approximately
3.51248 and American price of approximately 5.41492 by summing Poisson
jump counts before and after the ex-date. The included grid example
gives about 3.51437 and 5.40832 respectively.

## Run

```sh
fpm run --profile release --target heston_fd_vanilla -- --bates --cash < fixtures/bates_fd_cash_inputs.txt
fpm test --target test_bates_fd
```

With `--bates`, add `intensity log_mean log_stddev jump_order` after
the usual option and grid fields. With both flags, append the dividend
count after those four fields, then supply the individual dividend
rows. Use a zero event count to mix options with and without cash in
the same input. An optional verification script
`python tools/compare_quantlib_bates_fd.py --jobs 5` uses
QuantLib-Python 1.41.
