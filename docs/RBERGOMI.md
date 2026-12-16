# Rough Bergomi

`qf_rbergomi` implements the rough Bergomi model of Bayer, Friz and Gatheral
(2016), the standard benchmark for rough volatility, in a multi-factor Markov
("lifted") form:

    dS/S = (r − q) dt + √V dB,   B = ρW + √(1 − ρ²) W′,
    V_t = ξ0(t) exp(ηX_t − ½η² Var X_t),
    X_t = √(2H) Γ(H + ½) Σᵢ wᵢ Yᵢ,   Yᵢ = ∫₀ᵗ e^{−γᵢ(t−s)} dW_s.

- **X** approximates the Riemann–Liouville process √(2H)∫(t − s)^{H−½}dW. The
  factors (wᵢ, γᵢ) are the exponential-sum quadrature of `qf_rough_kernel`,
  shared with the [quadratic rough Heston](QRHESTON.md) model, for α = H + ½.
- **Forward variance.** E[V_t] = ξ0(t) exactly, with
  ξ0(t) = ξ∞ + (ξ0 − ξ∞)e^{−k_ξ t}, as in the quintic and two-factor Bergomi
  models.
- **What the lift leaves out.** The factors stop at 2000 a year. For H = 0.1,
  about 30% of the Riemann–Liouville variance at t = 0.05 sits at faster
  rates. That is noise on a scale of an hour or less, which averages out of
  integrated variance and of VIX. The compensator uses the lift's own
  variance, so E[V] = ξ0 still holds.

Parameters: `rbergomi_parameters(rho, h, eta, xi0, xi_inf, xi_kappa,
factors=12)`.

## VIX: exact samples and a closed form

Y(T) is Gaussian with covariance S_ij = (1 − e^{−(γᵢ+γⱼ)T})/(γᵢ + γⱼ). For
u > T, X_u = c(u)·Y(T) plus noise independent of F_T, with
c(u) = √(2H)Γ(H + ½) w e^{−γ(u−T)}. So

    E[V_u | F_T] = ξ0(u) exp(η c(u)·Y_T − ½η² c(u)ᵀ S c(u)),
    VIX_T² = 1e4/τ ∫_T^{T+τ} E[V_u | F_T] du,

in closed form given Y_T. The time integral uses Gauss–Legendre on 8 panels
graded toward u = T, where the fast factors decay.

- **Futures and options.** Y_T is sampled exactly, as a semidefinite Cholesky
  factor of S times normals, in antithetic pairs. There is no time
  stepping.
- **Control variate.** VIX² has an exact mean: 1e4/τ times the same
  quadrature of ξ0.
- **Parity.** The future uses the same paths and control, so VIX put-call
  parity is exact.

```fortran
type(rbergomi_parameters) :: m
m = rbergomi_parameters(rho=-0.9_dp, h=0.1_dp, eta=1.9_dp, xi0=0.03_dp, xi_inf=0.05_dp, xi_kappa=3.0_dp)
f = rbergomi_vix_future(m, 0.1_dp)                              ! f%future, f%expected_square
call rbergomi_vix_option_strip(side, m, strike, 0.1_dp, r, o)   ! present values
```

**The VIX smile is nearly flat.** With these parameters the 0.1-year VIX
calls have implied volatility 1.189, 1.194, 1.196, 1.199 and 1.203 at 0.8,
0.9, 1, 1.2 and 1.5 times the future. Given Y_T, VIX² is a sum of lognormals
in one Gaussian direction, so VIX is close to lognormal. That is the known
reason rough Bergomi cannot fit the upward VIX smile.

## SPX options: conditional Monte Carlo

This is as in `qf_qrheston`. Given W, each path contributes a Black price
with forward F·exp(ρI − ρ²V/2) and total variance (1 − ρ²)V, with left-point
sums I = Σ√V ΔW and V = ΣV Δt.

- **Factor steps.** Y ← e^{−γΔt}Y + √((1 − e^{−2γΔt})/(2γΔt))·ΔW keeps each
  factor's variance exact.
- **Compensator.** It uses the scheme's own variance of X, propagated
  exactly, so E[V_k] = ξ0(t_k) on the grid.
- **Controls.** The conditional forward (mean F, so put-call parity is exact)
  and ΣV Δt (mean Σξ0(t_k)Δt).

The defaults are 32768 paths and 1000 steps a year.

## Joint SPX + VIX fit

`fit_rbergomi_spx_vix(spx, futures_maturity, futures_price, vix, start,
lower, upper, weights, max_iterations, paths, steps_per_year)` in
`qf_vix_joint` fits six parameters (ρ, H, η, ξ0, ξ∞, k_ξ). η and the ξ's move
on a log scale. The CLI mode is `rbergomi`; a second argument sets the number
of paths:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- rbergomi 4096 < fixtures/vix_joint_skewed_rbergomi.txt
```

On the skewed market of [VIX_JOINT.md](VIX_JOINT.md), with 4096 paths the run
takes 42 s:

| fit | ρ | H | η | ξ0 | ξ∞ | k_ξ | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|---|---|---|---|
| SPX only | −0.739 | 0.262 | 1.67 | 0.0531 | 0.0498 | 50* | 2.0e−4 | 0.037 | 0.026 |
| joint | −0.766 | 0.49* | 1.90 | 0.0524 | 0.0446 | 14.9 | 9.4e−4 | 4.3e−3 | 0.014 |

\* at a bound.

The joint fit gives up roughness: H goes to its bound, 0.49. The fixture's
SPX prices come from Heston, which is not rough, and a smoother X makes VIX
less volatile. The 0.05-year VIX smile stays flat:

| K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|
| quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| joint rough Bergomi | 0.97 | 0.97 | 0.96 | 0.96 | 0.97 |

## Verification

`test/test_rbergomi.f90` (about 1 minute) checks:

- **Kernel.** The scaled factor sum is within 0.3% of √(2H)t^{H−½} at
  t = 0.02, 0.1, 0.5 and 2.
- **Covariance.** wᵀS(t)w matches a fine quadrature of the lifted kernel
  squared to 1e−6. The decomposition behind the VIX formula,
  Var X_{T+s} = c(s)ᵀS(T)c(s) + wᵀS(s)w, holds to 1e−12.
- **VIX.**
  - E[VIX²] = 1e4/τ∫ξ0 to 1e−12.
  - VIX² at a given state matches a 400000-point midpoint rule to 1e−8.
  - Spot VIX is √E[VIX²].
  - Put-call parity holds to 1e−12, and the future is below √E[VIX²].
  - The future from exact samples of Y_T agrees with one from Y_T built by
    time steps (separate code) within 4 standard errors.
- **SPX.** Put-call parity to 1e−11. Calls agree with plain Monte Carlo of
  ln S (Euler factors at 20000 steps a year, the exact continuous
  compensator, its own random numbers) within 4 combined standard errors
  plus 0.2%.
- **Joint fit.** A small market priced by the model (4096 paths): the
  residuals vanish at the truth. From a perturbed start, the fit reaches
  RMSE 4.5e−12 and recovers H, η and ρ to 1e−4.
