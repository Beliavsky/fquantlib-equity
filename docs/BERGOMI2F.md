# Two-factor Bergomi

`qf_bergomi2f` implements Bergomi's two-factor forward-variance model, the
industry benchmark for SPX/VIX consistency. Forward variances are driven by
two Ornstein–Uhlenbeck factors:

    ξ_t(u) = ξ0(u) exp(2ν x_t^u − 2ν² χ(t, u)),
    x_t^u = α[(1 − θ) e^{−k1(u−t)} X1_t + θ e^{−k2(u−t)} X2_t],
    dXi = −ki Xi dt + dWi,   Xi_0 = 0,   d⟨W1, W2⟩ = ρ12 dt.

Where:

- **α** = 1/√((1 − θ)² + θ² + 2ρ12θ(1 − θ)) normalizes x, so 2ν is the
  lognormal volatility of a very short forward variance.
- **χ(t, u)** = Var x_t^u makes every ξ_t(u) a martingale with mean ξ0(u).
- **Spot:** dS/S = (r − q)dt + √ξ_t(t) dZ, with d⟨Z, Wi⟩ = ρ_si dt.
- **Initial curve:** ξ0(u) = ξ∞ + (ξ0 − ξ∞)e^{−k_ξ u}.
- **Parameters:** ten in all, (ν, θ, k1, k2, ρ12, ρs1, ρs2, ξ0, ξ∞, k_ξ). The
  3×3 correlation matrix of (Z, W1, W2) must be positive semidefinite.

## VIX futures and options

VIX_T² = 1e4/τ ∫_T^{T+τ} ξ_T(u) du. With (X1_T, X2_T) = Lz, z a standard
normal in R², and Gauss–Legendre nodes s_j in [0, τ]:

    VIX_T² = Σ_j c_j exp(a_j z1 + b_j z2).

So futures and options are two-dimensional Gaussian integrals:

- **Outer:** composite Gauss–Legendre in z2, 20 panels of 12 nodes on ±10.
- **Inner:** the same rule in z1. A panel where the sampled payoff changes
  sign is split at the root, found by bisection, and integrated piecewise.
- **Cost:** the exponentials factor, e^{a z1}·e^{b z2}, so each grid point
  costs one dot product. One grid serves every strike of an expiry.
- **E[VIX²]** has the closed form Σ c_j e^{(a_j² + b_j²)/2}, which equals
  1e4/τ ∫ξ0.

VIX is close to lognormal, so the VIX smile is nearly flat. With ν = 1.5,
θ = 0.25, k1 = 8 and k2 = 0.35, the implied volatility is 0.893 at the money
and 0.898 at 1.4F. That is the model's well-known weakness against a market
VIX smile that rises steeply, and the contrast with the
[quintic OU model](QUINTIC_OU.md).

## SPX options: conditional Monte Carlo

This follows the scheme of `qf_quintic_ou`:

- **Conditioning:** given (W1, W2), ln S_T is Gaussian. With
  a = R⁻¹(ρs1, ρs2) and ρe² = a·(ρs1, ρs2), each path contributes a
  Black–Scholes price with forward F·exp(I − ρe²V/2) and total variance
  (1 − ρe²)V, where I = ∫σ(a1 dW1 + a2 dW2).
- **Itô's formula:** σ_t = g(t)e^{νy_t}, with y_t = x_t^t, whose martingale
  part B_y is a standard Brownian motion. The part of I along B_y comes from
  Itô's formula:

      ∫σ dB_y = (σ_T − σ_0 − ∫(g′/g + ν²/2)σ dt)/ν − ∫σ μ_y dt.

  Only the orthogonal remainder is an Euler sum. It vanishes when the spot
  correlations lie along y. Below ν = 0.001 the whole integral is an Euler
  sum.
- **Factors:** they move by their exact joint Gaussian transitions.
- **Variance reduction:** antithetic pairs plus regression on the conditional
  forward and V, as for quintic. Put-call parity holds to rounding.
- **Random numbers:** Philox with a fixed seed.

```fortran
call bergomi2f_price_strip(side, spot, strike, T, r, q, model, out, paths=32768, steps_per_year=1000)
call bergomi2f_vix_option_strip(side, model, strike, T, r, vout)    ! vout%future, vout%expected_square
f = bergomi2f_vix_future(model, T)
```

## Joint SPX + VIX fit

`fit_bergomi2f_spx_vix` and `bergomi2f_spx_vix_residuals` in `qf_vix_joint`
take optional `paths` and `steps_per_year`. The CLI mode is `bergomi2f`:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- bergomi2f < fixtures/vix_joint_skewed_bergomi2f.txt
```

On this little data, ten parameters have flat directions: θ, k2 and ρ12
trade off against each other, so convergence is slow (see Verification). The
skewed-market fit has not been run yet. Like the quintic fit, it prices SPX
by Monte Carlo at every evaluation.

## Verification

`test/test_bergomi2f.f90` (about 1m40s at -O2 with OpenMP, mostly the joint
fit) checks:

- **VIX, four cases**, including one-factor θ = 0. They are checked against a
  scipy reference that works in the factor variables, with 64-point time
  quadrature and adaptive quadrature in (z1, z2) split at the roots.
  - Futures to 1e−10, calls to 1e−9 (they agree to about 1e−15).
  - E[VIX²] to 1e−12; VIX parity to 1e−11.
  - The first version passed the future but missed the calls by up to 3e−4.
    The Gauss–Legendre nodes came in descending order, so the root bracket
    was inverted.
- **ν = 0**, with ρs = 0. The VIX future equals √(1e4/τ ∫ξ0), and SPX options
  equal Black–Scholes on ∫ξ0 to 1e−6.
- **SPX against brute force.** An independent log-Euler simulation of S has
  its own random numbers and 4000 steps a year. Five strikes at T = 0.25
  agree within 2 combined standard errors.
- **SPX.** Put-call parity to 1e−11, and bit-for-bit reproducibility.
- **Joint fit.** A small market priced by the model: two SPX expiries, two
  futures and two VIX expiries, with 4096 paths. Residuals vanish at the
  truth.
  - From about 3% off, the fit reaches rmse 1.7e−7 in 40 iterations, at full
    rank, but stops on the iteration limit (status 6).
  - From 10% off, it is still creeping after 100 iterations (rmse 3e−6), with
    θ, k2 and ρ12 well away from the truth.
