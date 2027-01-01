# Quintic Ornstein–Uhlenbeck volatility

`qf_quintic_ou` implements the quintic OU model of Abi Jaber, Illand and Li
(2022), built to fit SPX and VIX smiles jointly:

    dS/S = (r − q) dt + σ_t dB,   B = ρW + √(1 − ρ²) W′,
    σ_t = g0(t) p(X_t),   p(x) = a0 + a1 x + a3 x³ + a5 x⁵,
    X_t = ε^{H−1/2} ∫₀ᵗ e^{−(1/2−H)(t−s)/ε} dW_s.

- **X** is an OU process started at 0, with mean reversion κ = (½ − H)/ε and
  volatility η = ε^{H−1/2}. A small ε and an H below ½ give large short-dated
  vol-of-vol, which mimics rough volatility with a Markov state.
- **g0** normalizes the forward variance: g0(t)² = ξ0(t)/E[p(X_t)²], so
  E[σ_t²] = ξ0(t). Here ξ0(t) = ξ∞ + (ξ0 − ξ∞)e^{−k_ξ t}.
- **Scale:** a common scale of the a's cancels, so fits fix a1 = 1.

Because p is nearly odd with positive cubic and quintic terms, VIX is roughly
|X_T| stretched convexly. That gives a right-skewed VIX and an upward VIX
smile, while ρ < 0 gives the SPX skew.

## VIX futures and options

Given X_T, X_u is Gaussian with mean e^{−κ(u−T)}X_T. So E[p(X_u)² | X_T] is a
degree-10 polynomial in X_T, with coefficients from Gaussian moments, and

    VIX_T² = 1e4/τ ∫_T^{T+τ} g0(u)² E[p(X_u)² | X_T] du

is a degree-10 polynomial in a standard normal. The time integral uses
Gauss–Legendre on 8 panels graded toward u = T.

Futures and options are one-dimensional Gaussian integrals:

- The roots of VIX(z) = K are found by scanning and bisection.
- The integral is split at the roots and on a 0.5 grid over ±13, with
  16-point Gauss–Legendre.
- The result is accurate to about 1e−11.

```fortran
type(quintic_parameters) :: m
m = quintic_parameters(rho=-0.65_dp, h=-0.1_dp, eps=1/52.0_dp, a0=0.01_dp, a1=1.0_dp, a3=0.214_dp, &
    a5=0.227_dp, xi0=0.03_dp, xi_inf=0.05_dp, xi_kappa=3.0_dp)
f = quintic_vix_future(m, 0.1_dp)                         ! f%future, f%expected_square
call quintic_vix_option_strip(side, m, strike, 0.1_dp, r, o)   ! present values
```

`quintic_vix_polynomial(m, T, b)` returns the coefficients of VIX_T² in z.

## SPX options: conditional Monte Carlo

Given the W path, ln S_T is Gaussian (Romano–Touzi), so each path
contributes a Black–Scholes price with forward F·exp(ρI − ρ²V/2) and total
variance (1 − ρ²)V, where I = ∫σ dW and V = ∫σ² dt. Only X is simulated, by
its exact Gaussian transitions.

- **No stochastic integral:** Itô's formula on P(x) = ∫₀ˣ p gives
  p(X)dW = (dP(X) + (κXp − ½η²p′)dt)/η. So I uses only ∫g0 dP(X) (g0
  deterministic) and trapezoidal time integrals. At 250 steps a year, the
  left-point Itô sum put the 5500 call at 1.56 against 0.876 exact; this
  scheme gives 0.857.
- **Graded steps near t = 0.** The grid takes geometric steps from 1e−7,
  growing by 1.3, up to the uniform step, then uniform steps. E[p(X_t)²]
  rises from a0² within about a0²/η² of t = 0, so g0 falls steeply there.
  - **The old uniform grid was biased.** With a0 = 0.01, a uniform grid of
    1000 steps a year put a one-month at-the-money put at 126.7 against
    about 56 converged. It needed 16,000–64,000 steps a year to converge,
    because the first step's Itô terms were scaled by g0(0) = √ξ0/a0.
  - **The graded grid converges at a few hundred steps a year.**
  - Parameters with a larger a0 were barely affected. At a0 = −2 the
    at-the-money price moved 0.2 percent. The Schöbel–Zhu limit test
    (a3 = a5 = 0) passes on either grid.
  - For the example parameters above (a0 = 0.01, T = 0.1, spot 5000, 65536
    paths), the at-the-money call is 56.90 (standard error 0.12) and the
    5500 call 1.707 (0.025).
- **Antithetic pairs.**
- **Control variates:** a per-strike regression on two controls with known
  means. The conditional forward has mean F, and V has mean equal to the
  trapezoid sum of ξ0, exactly, because X's marginals are exact. A call and a
  put differ by fwd − K on every path, so their coefficients differ by (1, 0)
  and put-call parity holds to rounding. An empirical martingale rescaling
  was tried and dropped: it is a common factor across paths, and the
  reported standard error understated the seed-to-seed spread threefold.
- **Common random numbers:** counter-based Philox numbers, with the path
  and step in the counter. A fixed seed gives prices smooth in the
  parameters, which the calibration's finite-difference Jacobian needs.

```fortran
call quintic_price_strip(side, spot, strike, T, r, q, m, out, paths=32768, steps_per_year=1000)
! out%price, out%standard_error
```

The defaults are 32768 paths and 1000 steps a year (`quintic_default_paths`,
`quintic_default_steps`). At T = 0.1 with 65536 paths, the standard error is
about 0.17 on a 116 at-the-money premium (spot 5000), and 0.002 on a 0.88
call at 1.1·spot. That run takes about 0.5 s.

## Joint SPX + VIX fit

`fit_quintic_spx_vix(spx, futures_maturity, futures_price, vix, start, lower,
upper, weights, max_iterations, paths, steps_per_year)` in `qf_vix_joint`
fits nine parameters (ρ, H, ε, a0, a3, a5, ξ0, ξ∞, k_ξ). The start's a1 is
ignored. `quintic_spx_vix_residuals` evaluates the three blocks. The CLI mode
is `quintic`:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- quintic < fixtures/vix_joint_skewed_quintic.txt
```

Each residual evaluation prices every SPX slice by Monte Carlo (the
fixture's maturities 0.1, 0.25 and 0.5 come to 850 steps for each of 32768
paths), so this fit is far slower than the closed-form models. The
skewed-market fit has not been run to completion yet.

## Verification

`test/test_quintic_ou.f90` (about 15 s at -O2 with OpenMP) checks:

- **Schöbel–Zhu limit.** p(x) = x with ξ0(t) = c·Var X_t makes g0 constant,
  so σ = √c·X, which is Schöbel–Zhu with σ0 = θ = 0. Two cases:
  (H, ε) = (−0.1, 1/52) and (0.1, 0.1).
  - VIX future, E[VIX²] and three options agree with `qf_schobel_zhu` to
    1e−11.
  - Five SPX options agree within 4 standard errors (plus 0.2% for time
    discretization).
- **VIX with the paper-like parameters.** Futures and calls agree with a
  scipy reference to 1e−9. The reference takes E[p(X_u)² | X_T] by
  Gauss–Hermite quadrature, not moments.
  - VIX put-call parity holds to 1e−12.
  - E[VIX²] = 1e4/τ ∫ξ0 to 1e−7.
  - The VIX smile slopes up: implied volatility at 1.4F exceeds that at F
    by more than 0.1.
- **SPX.** Put-call parity to 1e−11. Bit-for-bit reproducibility. A second
  seed agrees within 5 combined standard errors.
- **Joint fit.** A small market priced by the model: two SPX expiries, two
  futures and two VIX expiries, with 4096 paths. Residuals vanish at the
  truth. From about 10% off, the fit reaches rmse 1e−12 in 8 iterations, at
  rank 8 of 9 (status 5). On this little data, H, ε, a3 and a5 trade off
  along a flat direction (fitted H = −0.087, ε = 0.0188 against −0.1 and
  0.0192). So the test checks the fit, not the parameters.
