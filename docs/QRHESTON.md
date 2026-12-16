# Quadratic rough Heston

`qf_qrheston` implements the quadratic rough Heston model of Gatheral,
Jusselin and Rosenbaum (2020), built to fit SPX and VIX smiles jointly. It
uses the multi-factor Markov ("lifted") form:

    dS/S = (r − q) dt + √V dB,   B = ρW + √(1 − ρ²) W′,
    V = a(Z − b)² + c,   Z = z0 + Σᵢ wᵢ Yᵢ,
    dYᵢ = (−γᵢYᵢ + λ(θ − Z)) dt + √V dW,   Yᵢ(0) = 0.

- **Z** approximates the rough Volterra process z0 + ∫K(t − s)[λ(θ − Z)ds +
  √V dW], with kernel K(t) = t^{α−1}/Γ(α), ½ < α < 1 (H = α − ½).
- **Zumbach effect.** With ρ = 1, the paper's model, Z is a rough filter of
  past returns. While Z < b, falls raise V: the leverage effect comes from
  the quadratic, not from a correlation.
- **Volatility noise.** With ρ < 1, volatility also has noise of its own,
  which a pure path-dependent model such as [PDV](PDV.md) lacks (see the
  VVIX results in [PDV_HISTORY.md](PDV_HISTORY.md)).
- **Positivity.** V ≥ c > 0 on every path, so no scheme needs a floor.
- **Scale and origin.** Z's noise has scale 1: a, b, θ and z0 absorb any
  other. Shifting z0, b and θ by the same amount shifts Z and changes
  nothing else, so z0 only sets the origin; fits hold it (at 0 in the CLI).

Parameters: `qrh_parameters(rho, alpha, lambda, theta, a, b, c, z0,
factors=12)`.

## The kernel as a sum of exponentials

The factors come from `qf_rough_kernel`, which [rough Bergomi](RBERGOMI.md)
shares. K(t) = ∫e^{−γt} μ(dγ), with μ(dγ) = γ^{−α}/(Γ(α)Γ(1 − α)) dγ. In
x = ln γ the integrand is analytic and decays doubly exponentially for large
x, so the trapezoid rule converges exponentially:

- n − 1 nodes equally spaced in x, from γ = 0.05 to 2000 a year;
- one more factor holding μ's mass below the first node, at its mean rate.

With the default 12 factors the sum is within 0.15% of K for t from a week
to two years (20 factors: 0.06%). `qrh_kernel(m, w, gamma)` returns the
factors. The binned quadrature of Abi Jaber and El Euch (2019) was tried
first: with 10 factors it missed K by 10% at t = 0.1.

## VIX: an exact quadratic form in the factors

V is quadratic in the state Y and the drift of Y is linear. So the expected
integrated variance is exactly quadratic in the starting state:

    f(s, y) = E[∫₀ˢ V du | Y₀ = y] = f0(s) + g(s)·y + y·Q(s)y.

Applying the generator of Y, plus the running reward V, to a quadratic gives
a quadratic. With e = (1, …, 1), A = −diag(γ) − λe wᵀ, β = λ(θ − z0)e,
d = z0 − b and k = 1 + eᵀQe (the diffusion term):

    Q′ = AᵀQ + QA + k a w wᵀ,
    g′ = Aᵀg + 2Qβ + 2k a d w,
    f0′ = β·g + k(a d² + c),

linear ODEs from zero at s = 0, solved by RK4
(`qrh_variance_functional`). The model is time-homogeneous, so at every T

    VIX_T² = 1e4/τ · f(τ, Y_T),   E[VIX_T²] = 1e4/τ · (f0(T + τ) − f0(T)).

Futures and options therefore need Monte Carlo of Y up to T only, with no
inner simulation and no regression:

- antithetic pairs, with VIX_T² (exact mean) as a control variate;
- the future uses the same paths and control, so VIX put-call parity is
  exact;
- `qrh_vix_future(m, T)` and `qrh_vix_option_strip(side, m, strike, T, r,
  out)` return the price, its standard error, the future and E[VIX²].

## SPX options: conditional Monte Carlo

Given W, ln S_T is Gaussian (Romano–Touzi). Each path contributes a Black
price with forward F·exp(ρI − ρ²V/2) and total variance (1 − ρ²)V, where
I = Σ√V ΔW and V = ΣV Δt at left points, so that E[exp(ρI − ρ²V/2)] = 1
exactly. With ρ = 1 the price is the pathwise payoff.

- **Steps.** An exponential integrator with each factor's exact OU weights:
  Y ← e^{−γΔt}Y + (1 − e^{−γΔt})/γ · λ(θ − Z) + √((1 − e^{−2γΔt})/(2γΔt)) ·
  √V ΔW. The fast factors (γ up to 2000) stay stable and keep their
  variance.
- **Controls** per strike: the conditional forward (mean F, so put-call
  parity holds exactly) and I (mean 0).
- **Antithetic pairs and fixed random numbers** (counter-based Philox), so
  prices are smooth in the parameters.

The defaults are 32768 paths and 1000 steps a year (`qrh_default_paths`,
`qrh_default_steps`).

## Joint SPX + VIX fit

`fit_qrh_spx_vix(spx, futures_maturity, futures_price, vix, start, lower,
upper, weights, max_iterations, paths, steps_per_year)` in `qf_vix_joint`
fits seven parameters (ρ, α, λ, θ, a, b, c), holding start's z0 and number
of factors. λ, a and c move on a log scale. A first version also fitted z0:
on the recovery test it reached RMSE 8e−13 with θ, b and z0 all shifted by
−0.012 from the truth, the invariance above. `qrh_spx_vix_residuals` evaluates
the three blocks. The CLI mode is `qrheston`:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- qrheston 4096 < fixtures/vix_joint_skewed_qrheston.txt
```

The optional second argument sets the number of paths. At the default 32768,
a run on this fixture had not finished after 50 minutes; at 4096 it takes 6
minutes. On the skewed market of [VIX_JOINT.md](VIX_JOINT.md):

| fit | ρ | α | λ | θ | a | b | c | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|---|---|---|---|---|
| SPX only | 0.766 | 0.99* | 2.44 | 0.035 | 1.96 | 0.155 | 1e−4* | 2.3e−4 | 0.043 | 0.033 |
| joint | 0.787 | 0.978 | 0.275 | 1.0* | 1.62 | 0.142 | 0.0175 | 2.0e−3 | 2.8e−3 | 0.0077 |

\* at a bound. The joint fit stopped at the 100-iteration limit (status 6).

- **Lowest VIX-option error.** This is the lowest of the models on this
  market (3/2: 0.0089), at an SPX cost close to the 3/2 model's (1.8e−3).
- **Roughness.** As with rough Bergomi, α goes to nearly 1: the fixture's
  SPX prices come from Heston, which is not rough.
- **The VIX smile at 0.05 years** slopes up, as the market's does, though
  less steeply:

| K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|
| quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| joint quadratic rough Heston | 0.94 | 1.03 | 1.09 | 1.14 | 1.18 |

## Verification

`test/test_qrheston.f90` checks:

- **Kernel.** The factor sum is within 0.3% of t^{α−1}/Γ(α) at t = 0.02,
  0.1, 0.5 and 2, for 12 and 20 factors.
- **VIX functional, two ways.**
  - Against forward moment equations, derived separately (E[Y] and E[YYᵀ]
    from a displaced state, integrated by fine RK4): to 1e−8 over 30 days
    and half a year.
  - Against Euler Monte Carlo of ∫V (from Y = 0 over half a year, and from
    a displaced state over 30 days): within 4 standard errors.
- **VIX.** Put-call parity to 1e−12. The future is below √E[VIX²]. At
  maturity 0, VIX equals 100√(f(τ, 0)/τ). The future at 1000 and 4000
  steps a year agrees to 0.3%. The future and a call agree with
  brute-force nested Monte Carlo (3000 outer Euler paths, 200 inner paths
  each).
- **SPX.** Put-call parity to 1e−11. Calls agree with plain Monte Carlo of
  ln S (Euler, its own random numbers and its own W′) within 4 combined
  standard errors, for ρ = 0.7 and ρ = 1.
- **Shift invariance.** Shifting z0, b and θ together leaves ∫E[V] unchanged
  to 1e−12.
- **Joint fit.** A small market priced by the model (two SPX expiries, two
  futures, two VIX expiries, 4096 paths): residuals vanish at the truth, and
  a fit from a perturbed start brings the RMSE below 1e−6 and recovers ρ, α,
  θ and b to 1e−4.
