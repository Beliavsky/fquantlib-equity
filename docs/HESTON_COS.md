# Fourier-cosine pricing for European Heston options

This is a **targeted QuantLib 1.41 port** of the European payoff series and
cumulant calculation in [COSHestonEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/coshestonengine.cpp).
It is a second numerical method for the **same Heston model**, not a
second model. The shared-strike implementation, stability checks and
fallback are qf-equity additions. Upstream notices are in
`licenses/quantlib-heston-cos.txt`.

## Fortran

`heston_cos_price` is pure elemental. For repeated pricing with common
expiry, carry and model parameters, use the pure strip interface:

```fortran
use, intrinsic :: iso_fortran_env, only: int64
use qf_equity, only: dp, qf_call, qf_put
use qf_heston, only: heston_parameters, heston_result, heston_cos_price_strip
type(heston_result) :: result(2)
type(heston_parameters) :: p
integer(int64) :: evals
integer :: fallbacks

p = heston_parameters(0.04_dp, 1.5_dp, 0.04_dp, 0.35_dp, -0.65_dp)
call heston_cos_price_strip([qf_put, qf_call], 100.0_dp, [95.0_dp, 105.0_dp], &
    1.0_dp, 0.04_dp, 0.02_dp, p, result, evals, fallbacks)
```

Check `result%status` as with [the existing Heston API](HESTON.md).
The strip counters are characteristic-function evaluations for the whole
batch and the number of contracts sent to the existing Fourier solver.
Invalid inputs are not counted as fallbacks. Expiry and deterministic
limits use the existing analytic paths. There are no changes to the default
pricer or calibrator.

The optional `tolerance` defaults to `1e-9` of the larger discounted
spot-forward or strike notional, not of the option premium. Optional
`terms` (default 256, range 16–4096) is the maximum number of terms per
domain including the constant coefficient. Optional `width` (default 16,
range 8–40) scales the standard deviation of log return to set the interval
half-width. The algorithm shares the characteristic function and its phase
across strikes, reuses adjacent matching strikes, and rotates payoff phases
with periodic re-anchoring. It uses a second interval and monitors the
magnitude of the last frequency blocks. These checks are **diagnostics, not
certified error bounds**. If the strike falls outside the checked interval,
the two widths disagree, the frequency series does not settle, or a wing
premium is numerically unresolved, that contract goes to the existing
Fourier strip. This differs from QuantLib's intrinsic-value shortcut.
As before, a premium indistinguishable from zero at the chosen price
tolerance is not suitable for implying volatility.

Scope: European plain calls and puts, continuous dividend yield and flat
rates; no early exercise, discrete cash dividends or Greeks.

## Run and reproduce

```sh
fpm run --profile release heston_cos_strip < fixtures/heston_cos_strip.txt
fpm run --profile release heston_cos_strip -- fourier < fixtures/heston_cos_strip.txt
python tools/check_heston_cos.py PATH_TO_HESTON_COS_STRIP 500
```

The CLI reads a header `spot maturity r q v0 kappa theta sigma rho tolerance
count repeats`, then `count` rows of `side strike` (put −1, call +1).
The optional `fourier` mode is the existing strip with fast quadrature
enabled; both modes receive the same tolerance. Only the Python oracle
requires QuantLib 1.41.

The [benchmark CSV](heston_cos_benchmark.csv) records absolute errors
against QuantLib's analytic Heston quadrature, with QuantLib's own COS
result shown separately as a diagnostic. Times are median CPU time per
strip over three alternating trials within the native CLI; startup and
printing are excluded. Both model parameters and repeated strikes
matter, so speed ratios are not guarantees. In the steep two-year
case all COS quotes fell back; in the one-day wide strip the outlying
strikes fell back. The incumbent is still the default.

On this Linux run, COS was roughly 1.5–3.3 times as fast on four
ordinary mixed put/call strips. The out-of-the-money-only one-year
strip was essentially a tie. Across 689 checks (including cases
that used Fourier fallback), the maximum absolute COS-mode error
against the analytic reference was below $0.000000001 per share.
