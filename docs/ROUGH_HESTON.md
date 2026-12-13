# European Rough Heston

**Targeted QuantLib 1.44 port:** the European plain call/put Adams
predictor–corrector path of [AnalyticRoughHestonEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/analyticroughhestonengine.cpp)
and [FractionalAdams](https://github.com/lballabio/QuantLib/blob/v1.44/ql/math/ode/fractionaladams.hpp).
The qf-equity addition is a native mixed call/put strike strip using the same
129 characteristic-function evaluations for all strikes at one expiry.
No QuantLib, C++, Python, or network access is required to build or run
the native engine. Attribution and license: `licenses/quantlib-rough-heston.txt`.

```fortran
use qf_equity, only: dp, qf_call, qf_put
use qf_heston, only: heston_parameters
use qf_rough_heston, only: rough_heston_parameters, rough_heston_result, &
    rough_heston_diagnostics, rough_heston_price_strip
! In the declarations:
type(rough_heston_parameters) :: model
type(rough_heston_result) :: price(2)
type(rough_heston_diagnostics) :: diag
! In the executable section:
model = rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
call rough_heston_price_strip([qf_call,qf_put],100._dp,[100._dp,100._dp],1._dp,.03_dp,0._dp,model,price,diag)
```

The Heston parameter order is initial variance, mean reversion, long-run
variance, vol-of-vol and correlation; the final parameter is the Hurst exponent
\(H\), with \(0<H\leq 1/2\). \(H=1/2\) is the classical Heston limit.
Maturity is a year fraction. Rates and continuous yields are continuously
compounded; to use supplied deterministic discount factors at a single expiry,
pass the corresponding effective rate and yield. The equity forward is
\(S_0 e^{(r-q)T}\). Fixed cash dividends, early exercise, and calibration are not included. The optional
[Padé solver](ROUGH_HESTON_PADE.md) and [lifted solver](ROUGH_HESTON_LIFTED.md) are available.

- `rough_heston_price` is a pure elemental convenience wrapper.
- `rough_heston_price_strip` is pure and shares the characteristic transform.
- `rough_heston_log_cf` is pure elemental and returns the log transform of
  \(\log(S_T/F_T)\), not \(\log S_T\). An invalid input or failed solve returns
  complex NaN. Its nonzero imaginary component convention is \(e^{izx}\).
- Each price has a status. `qf_expired` returns intrinsic at zero maturity;
  `qf_invalid` and `qf_no_convergence` return NaN. Check the strip diagnostics
  even for `qf_ok`: it means a finite, bounded price, not a convergence proof.

The method solves the fractional Riccati equation of order \(H+1/2\) with a
uniform-grid Adams method, followed by ordinary and Riemann–Liouville
integrals of the Riccati solution. It inverts the forward-normalized transform
using QuantLib's Black control variate and unscaled 128-point Gauss–Laguerre
rule. The optional `time_steps` defaults to 512 (accepted range 1–8192).
The time solve costs O(steps²) per characteristic-function evaluation;
use a strip rather than repeating a scalar call for each strike.

As in QuantLib, unstable high-frequency characteristic values are zeroed,
not treated as genuine zeros of the transform. The strip reports the number
of dropped nodes, the first such frequency, the preceding magnitude, and
whether a subsequent node again passed the validity check. If truncation
begins while the transform is still material, or the value matters near a
wing or at very short maturity, refine the time grid and compare prices.
Refinement alone checks time discretization, not the fixed Fourier quadrature.

## Reproduce the checks

```text
fpm test --profile release test_rough_heston
fpm run --profile release rough_heston_demo
```

The native tests check nine independent benchmark prices from QuantLib's
test suite, put–call parity, shared/scalar pricing, characteristic-function
normalization and symmetry, expiry and input handling, and classical Heston
and constant-variance Black limits.

The optional `tools/compare_quantlib_rough_heston.py` compares 120 native
prices with QuantLib 1.44. Build `tools/rough_heston_oracle_grid.f90` against
the FPM library, or compile these `src` modules in order with the driver:
`qf_brent`, `qf_equity`, `qf_dates`, `qf_discount`, `qf_bsm_hull_white`,
`qf_heston`, `qf_rough_heston`. Then pass its executable to the Python script
with the optional QuantLib 1.44 Python package installed.

On the three tested models, four expiries (14–730 days), and five strikes
priced both ways, maximum absolute difference was 1.32e-12 per share
against QuantLib using the same discretization. The maximum difference
between 512 and 1024 steps was 0.000102 per share on that grid.
Against the nine independent prices the largest error was 0.000071 per share.
These are numerical verification results, not evidence of a better market fit.
