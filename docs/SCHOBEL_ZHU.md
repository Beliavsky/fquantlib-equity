# Schöbel–Zhu (Stein–Stein) stochastic volatility

`qf_schobel_zhu` prices SPX options, VIX futures and VIX options under
Schöbel and Zhu (1999), Stein–Stein with spot-vol correlation. Volatility
itself is Ornstein–Uhlenbeck:

    dS/S = (r − q) dt + σ_t dW1,   dσ = κ(θ − σ) dt + ν dW2,   d⟨W1, W2⟩ = ρ dt.

The variance is σ², so σ may cross zero; only σ² matters.

## SPX options

The characteristic function of x = ln(S_T/F) is exp(A + Bσ0 + ½Cσ0²). With
β = κ − ρνiu, d = √(β² + ν²(u² + iu)) and g = (β − d)/(β + d):

    C = (β − d)/ν² · (1 − e^{−2dT}) / (1 − g e^{−2dT}),
    B = κθ(β − d)/(dν²) · (1 − e^{−dT})² / (1 − g e^{−2dT}),
    A = ∫₀ᵀ [κθB + ½ν²(B² + C)] ds.

- **∫C** has the Heston-like closed form, with log1p for small g.
- **∫B and ∫B²** use Gauss–Legendre on a grid graded toward s = 0, where the
  boundary layer has width 1/Re d.
- **(β − d)/ν²** is computed as −(u² + iu)/(β + d), which has no
  cancellation as ν → 0.
- **Options** use the Lewis formula (`lewis_strip`, as for SVVJ).

`sz_price_strip(side, spot, strike, T, r, q, model, out, evaluations,
tolerance)` prices a strip. A five-strike strip takes about 15 ms.

## VIX futures and options

Over a 30-day window τ, E[σ_s² | σ_T] is quadratic in σ_T, so

    VIX_T²/1e4 = a2 σ_T² + a1 σ_T + a0,

with:

- e1 = (1 − e^{−κτ})/(κτ) and e2 = (1 − e^{−2κτ})/(2κτ);
- a2 = e2, a1 = 2θ(e1 − e2), a0 = θ²(1 − 2e1 + e2) + ν²(1 − e2)/(2κ).

σ_T is Gaussian with mean θ + (σ0 − θ)e^{−κT} and variance
ν²(1 − e^{−2κT})/(2κ). Futures and options are one-dimensional Gaussian
integrals. The integration range is split at the roots of VIX(z) = K and done
by Gauss–Legendre on ±12 standard deviations, to about 1e−14. ρ doesn't enter
VIX prices.

`sz_vix_future(model, T)` returns `future` and `expected_square` (E[VIX²]).
`sz_vix_option_strip(side, model, strike, T, r, out)` returns present values
and the future.

Because VIX ≈ 100·√(a2σ_T² + …) is close to |σ_T| when a0 is small, VIX is
roughly Gaussian when σ_T stays away from zero. A Gaussian VIX has Black-76
implied volatilities that fall with strike. The model's VIX smile slopes down,
like Heston's.

## Joint SPX + VIX fit

`fit_sz_spx_vix` and `sz_spx_vix_residuals` in `qf_vix_joint` fit (σ0, κ, θ,
ν, ρ). The CLI mode is `schobel_zhu`:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- schobel_zhu < fixtures/vix_joint_skewed_sz.txt
```

On the skewed market of [VIX_JOINT.md](VIX_JOINT.md), started from
(0.22, 1.5, 0.2, 0.35, −0.7):

| fit | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|
| SPX only | 6.6e−5 | 2.6e−3 | 0.0390 |
| joint | 7.2e−4 | 6.9e−3 | 0.0199 |
| joint Heston, for comparison | 7.1e−4 | 5.2e−3 | 0.0193 |

The joint fit is σ0 = 0.221, κ = 0.74, θ = 0.001 (at its lower bound),
ν = 0.217 and ρ = −0.80. Implied volatilities of the VIX options:

| T | K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|---|
| 0.05 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.05 | joint SZ | 1.03 | 0.96 | 0.90 | 0.84 | 0.78 |
| 0.13 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.13 | joint SZ | 1.05 | 0.97 | 0.91 | 0.86 | 0.80 |

The VIX smile slopes the wrong way, as Heston's does, and the fit is no
better than Heston's. The joint fit took about 4 minutes with OpenMP.

## Verification

`test/test_vix_models.f90` checks:

- **Characteristic function.** At three (u, parameter) points, against an
  mpmath solution of the Riccati ODEs, to 1e−10 or better. φ(−i) = 1 to 1e−14.
- **Black–Scholes limit.** At ν = 1e−6 and ρ = 0, three strikes agree with
  Black–Scholes on the integrated deterministic variance to 1e−8. With ρ ≠ 0
  the leading correction is of order ρν, which is too large for this test.
- **Put-call parity** with a skew, to 1e−9.
- **VIX, three cases.** Futures, calls and puts against mpmath, to 1e−12.
  mpmath computes E[σ_s² | σ_T] by direct quadrature, not from e1 and e2, and
  splits its integrals at the payoff kink.
- **E[VIX²] against the log contracts** from the SPX characteristic function,
  2(E ln(S_T/F) − E ln(S_{T+τ}/F))/τ, to 1e−7. This ties the VIX side to the
  SPX side.
- **Joint recovery.** A small Schöbel–Zhu market: two SPX expiries of five
  strikes, two futures and four VIX options. The joint fit recovers all five
  parameters from 10% off to 1e−4 relative, in 8 iterations, with full rank.

The suite takes about 7 s at -O2 with OpenMP.
