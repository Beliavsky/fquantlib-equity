# Bates with deterministic time-varying jump intensity

**Targeted QuantLib 1.41 port.** This covers both
[`BatesDetJumpEngine` and `BatesDoubleExpDetJumpEngine`](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/batesengine.cpp#L49-L126).
The existing Heston diffusion and jump-size distributions are unchanged.
Only the Poisson arrival intensity varies deterministically:

```text
lambda(t) = theta_lambda + (lambda0 - theta_lambda) exp(-kappa_lambda t)
Lambda(T) = integral from 0 to T of lambda(t) dt
```

For a European option at maturity T, the jump component depends only
on `Lambda(T)`. The engine computes `Lambda(T)/T` and uses it as
the maturity-specific intensity in the existing compensated Fourier
solver. This is exact, not a discretization of the intensity path.
It applies equally to the normal and double-exponential log-jump laws.
The compensation uses the same integrated count as the jump transform.

Unlike the upstream expression, the native formula does not divide
by the initial intensity or by zero decay. A small-argument series
preserves the long-run-intensity contribution when the initial
intensity is zero and the decay is tiny. Both zero decay and an
initial intensity equal to the long-run intensity reduce to the
existing constant-intensity price. At expiry the existing payoff
convention applies.

## Interface

The pure elemental scalar routines and pure shared-strike routines
are re-exported by `qf_bates`:

```fortran
use qf_equity, only: dp, qf_put
use qf_bates, only: heston_parameters, heston_result, bates_jump_intensity, bates_det_jump_price
type(heston_parameters) :: h
type(bates_jump_intensity) :: p
type(heston_result) :: answer
h = heston_parameters(.04_dp, 1.3_dp, .045_dp, .45_dp, -.65_dp)
p = bates_jump_intensity(4._dp, 4._dp, .3_dp)  ! initial, decay, long-run
answer = bates_det_jump_price(qf_put, 100._dp, 100._dp, .5_dp, .06_dp, .06_dp, h, p, -.12_dp, .18_dp)
```

Use `bates_double_exp_det_jump_price` with an upward mean, downward
magnitude mean and upward probability instead of the last two normal
parameters. Append `_strip` after `_price` for the batch API. It
returns standard per-row price/error/status and shared evaluation
counts. Optional `tolerance` and `fast_quadrature` have the same
meaning as for constant-intensity strips.

`bates_mean_intensity` and `bates_cumulative_intensity` expose
the two quantities directly. They return NaN for invalid inputs.
Initial and long-run intensities must be in [0, 100] per year;
decay must be in [0, 1e6] per year; years must be in [0, 100].
Price calls also use the existing jump-moment, integrated-count
and quadrature limits. European only: no timed jump simulation,
early exercise, scheduled cash dividends or intensity calibration
is included. In particular, using a single maturity-effective
intensity for an entire Bermudan path would be wrong: each interval
needs its own expected jump count.

```sh
fpm run --profile release bates_det_jump_european < fixtures/bates_det_jump_european.txt
fpm test --profile release test_bates_det_jump
```

Each strip header is
`kind N S T r q v0 kappa theta sigma rho lambda0 kappaLambda thetaLambda j1 j2 p`.
Kind 0 uses normal log jumps with `j1=mean`, `j2=standard deviation`
and ignores `p`. Kind 1 uses double-exponential log jumps with
`j1=up_mean`, `j2=down_mean` and `p=up_probability`.
Then supply `N` rows of `side strike` (1 call, −1 put).

## Verified holdout

Front-loaded `(4,4,0.3)` and back-loaded
`(0.2,4,1.5359212946980743)` both have `Lambda(1)=1.2080580340`.
But their six-month counts are 0.94981 and 0.47918. With stochastic
Heston variance and all other inputs held fixed, the synthetic
at-the-money six-month prices were:

| Jump-size law | Front-loaded | Back-loaded | Both at one year |
| :--- | ---: | ---: | ---: |
| Normal | $9.05 | $7.30 | $10.87 |
| Double-exponential | $9.93 | $7.72 | $11.94 |

Both models agree across every checked one-year strike **within the
same jump-size law**. The same qualitative result holds in the
deterministic variance fixture. A single expiry cannot distinguish
these intensity profiles when the diffusion and jump sizes are fixed.

The optional check compares 300 prices against both actual QuantLib
C++ engines (maximum error $0.000000891/share) and 72 independent
Poisson mixture prices with deterministic variance (maximum error
$0.00000000150/share). The tests include zero initial intensity, zero
decay, tiny decay, common terminal mass, expiry, and put–call parity.
Details are in `benchmarks/bates_det_jump_holdout.csv`.

```sh
c++ -std=c++17 tools/bates_det_jump_quantlib.cpp $(pkg-config --cflags --libs quantlib) -o bates_det_ref
python tools/check_bates_det_jump.py PATH_TO_FORTRAN_CLI ./bates_det_ref
```

QuantLib 1.41, NumPy and SciPy are verification dependencies only.
