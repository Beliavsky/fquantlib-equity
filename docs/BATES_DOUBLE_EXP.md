# Double-exponential Bates for European vanilla strips

**Targeted QuantLib 1.41 port.** This adapts
[`BatesDoubleExpEngine::addOnTerm`](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/batesengine.cpp#L89-L103)
to qf-equity's existing Heston Fourier inversion. The shared-strike
interface and error checks are native qf-equity facilities. Upstream
attribution is in [licenses/quantlib-bates.txt](../licenses/quantlib-bates.txt).

The stock's diffusion still follows Heston. Jumps arrive at annual
Poisson intensity `lambda`. The log jump size is positive exponential
with probability `p` and mean `up_mean`, or negative exponential
with probability `1-p` and magnitude mean `down_mean`. The arguments
are **means, not exponential rates**. Recompensating for the expected
stock jump preserves the supplied stock forward. By contrast the
original Bates engine uses normal log jumps.

The implementation allows one-sided jumps, zero-size jumps and zero
intensity, and it takes the exact existing Heston path when jumps are
inactive. Require a finite stock jump moment (`0 <= up_mean < 1`),
nonnegative `down_mean` and `0 <= p <= 1`. The active-jump engine
supports deterministic positive integrated diffusion variance
(`vol_of_vol = 0`). Exactly zero diffusion with active jumps returns
`qf_no_convergence`: the pure compound-Poisson case has an atom, which
this Fourier tail rule does not price. Exercise is European only, with
flat deterministic rate/yield and no scheduled cash dividends. There
is no calibration, time-varying intensity or American/Bermudan engine
in this checkpoint.

## Use

```fortran
use qf_equity, only: dp, qf_put
use qf_bates, only: heston_parameters, heston_result, bates_double_exp_jumps, bates_double_exp_price
type(heston_parameters) :: h
type(bates_double_exp_jumps) :: jumps
type(heston_result) :: result
h = heston_parameters(.04_dp, 1.6_dp, .035_dp, .42_dp, -.55_dp)
jumps = bates_double_exp_jumps(1.6_dp, .08_dp, .23_dp, .25_dp)
result = bates_double_exp_price(qf_put, 100._dp, 85._dp, 14._dp/365, .04_dp, .01_dp, h, jumps)
```

Use the pure `bates_double_exp_price_strip` for common maturity and
market inputs, with mixed calls and puts and optional
`fast_quadrature=.true.`. It follows the existing Bates strip
interface and returns per-price status/error estimates, a shared
characteristic-function evaluation count and scalar fallback count.
The scalar entry point is `pure elemental`.

```sh
fpm run --profile release bates_double_exp_european < fixtures/bates_double_exp_european.txt
fpm test --profile release test_bates_double_exp
```

Each strip starts with
`N spot T rate yield v0 kappa theta vol_of_vol rho lambda up_mean down_mean p`,
then `N` rows of `side strike` (1 for a call, −1 for a put).
The next strip follows immediately, or the file ends. Rates are
continuously compounded and `T` is in years.

## Checks and comparison

- **200 prices against the actual QuantLib C++ engine**, from 14 days
  to three years and strikes from 65% to 145% of forward. The grid
  includes one-sided jumps, positive and negative stock–variance
  correlations, a non-Feller variance case, and negative rates. The
  maximum absolute price difference was $0.00000000146 per share.
  QuantLib uses adaptive Gauss–Lobatto in the reference runner.
- **54 independent deterministic-variance checks** split jump times
  into separate up/down Poisson counts and integrate the resulting
  gamma jump-size sums against conditional Black pricing. Maximum
  absolute difference was $0.00000560. The check also verifies that
  the mixture reproduces the stock forward.
- The native test covers put–call parity, zero-jump recovery of Heston,
  one inactive jump leg, expiry, invalid moment, deterministic variance,
  and guarded strip integration.

To reproduce independently, compile the optional C++ checker against
an installed QuantLib 1.41 and run the Python checker (NumPy and
SciPy). Neither is a dependency of the Fortran code.

```sh
c++ -std=c++17 tools/bates_double_exp_quantlib.cpp $(pkg-config --cflags --libs quantlib) -o bates_de_ref
python tools/check_bates_double_exp.py PATH_TO_FORTRAN_CLI ./bates_de_ref
python tools/compare_bates_jump_laws.py PATH_TO_DOUBLE_EXP_CLI PATH_TO_NORMAL_BATES_CLI
```

The synthetic comparison holds Heston parameters and the first two
moments of each log jump fixed, then adjusts the normal-jump intensity
separately at each expiry to match the same ATM-forward call. At 14
days both ATM prices are $1.998 per share, but the 75%-of-forward put
costs $0.186 under double-exponential jumps versus $0.144 under normal
jumps. The 115%-of-forward call goes the other way: $0.032 versus
$0.091. This is one asymmetric parameter choice, not a claim that
double-exponential jumps always produce dearer downside wings. See
`benchmarks/bates_double_exp_normal_comparison.csv` for all maturities.
