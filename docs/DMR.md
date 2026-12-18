# Double-mean-reverting model (Gatheral)

`qf_dmr` implements the double-mean-reverting (DMR) model of Gatheral
("Consistent modeling of SPX and VIX options", 2008):

    dS/S = (r − q) dt + √v dZ,
    dv   = κ1 (v′ − v) dt + η1 v^α dW1,
    dv′  = κ2 (θ − v′) dt + η2 v′^β dW2,

with d⟨Z, W1⟩ = ρ1 dt, d⟨Z, W2⟩ = ρ2 dt, d⟨W1, W2⟩ = ρ12 dt and α, β in [½, 3/2].

- **Two speeds.** The variance v reverts quickly (κ1) to a level v′. That
  level reverts slowly (κ2) to θ. This is the fast-plus-slow structure that
  the [VIX futures history](VIX_FUTURES_HISTORY.md) suggests, but futures
  alone can't pin down.
- **The powers set the VIX smile.** α = β = ½ is a double square-root
  (Heston-type) model, and its VIX smile slopes down. α = β = 1 is
  Gatheral's double lognormal model, whose VIX smile slopes up.
- **Elasticity.** The volatility of log v scales as v^(α−1). Gatheral used
  α, β ∈ [½, 1]. Here the range goes up to 3/2, where volatility of
  volatility rises with the level, as in the 3/2 model. On VIX history the
  elasticity is close to lognormal: about 0.94 from weekly changes,
  against 1.13 from daily changes, which include short-lived noise (see
  [VIX_ELASTICITY.md](VIX_ELASTICITY.md)). The data reject Heston's ½.
- **Hull–White type.** With η2 = 0, v′0 = θ and α = 1, the model is the
  mean-reverting lognormal (GARCH diffusion) variance.

Parameters: `dmr_parameters(v0, vp0, kappa1, kappa2, theta, eta1, eta2,
alpha, beta, rho1, rho2, rho12)`.

## Pricing

**VIX.** Both drifts are linear, so for any α and β, E_T[v_{T+s}] is linear
in (v_T, v′_T):

    VIX_T² = 1e4 (c0 + c1 v_T + c2 v′_T),
    c1 = (1 − e^{−κ1τ})/(κ1τ),
    c2 = (1/τ) ∫₀^τ κ1 (e^{−κ2 s} − e^{−κ1 s})/(κ1 − κ2) ds,
    c0 = θ (1 − c1 − c2).

The integral for c2 uses a stable form, so κ1 = κ2 is fine.
`dmr_vix_coefficients` returns the three coefficients.

VIX futures and options then need only the joint law of (v_T, v′_T), which
comes from Monte Carlo to T:

- **Control variate:** VIX², whose mean under the scheme is exact.
- **Exactness:** one simulation serves every strike, and VIX put-call
  parity holds exactly.
- **Interface:** `dmr_vix_future` and `dmr_vix_option_strip`.

**Simulation scheme.** Each variance moves by a lognormal step. Its mean is
the drift-implicit Euler mean and its variance is the Euler variance:

    m = (v + κ1 v′ dt)/(1 + κ1 dt),   s² = ln(1 + η1² v^{2α} dt / m²),
    v_next = m exp(s e1 − s²/2),

and v′ moves the same way.

- **Positivity:** variances stay positive for every α and β.
- **Exact means:** the discrete means follow a linear recursion exactly, so
  the control variates have exact means.

**SPX.** SPX prices come from Monte Carlo conditioned on (W1, W2), as in
[two-factor Bergomi](BERGOMI2F.md). Each path gives a Black–Scholes price
with:

- forward F exp(I − ρe²V/2);
- total variance (1 − ρe²)V.

Here I = Σ √v_n (a1 ΔW1 + a2 ΔW2), V = Σ v_n dt, a = R⁻¹(ρ1, ρ2) where R is
the correlation matrix of (W1, W2), and ρe² = a·(ρ1, ρ2). The sums are taken
at left points, so exp(I − ρe²V/2) is an exact discrete martingale.

Variance reduction:

- antithetic pairs;
- regression on the conditional forward and on V, whose means are known.
  The forward control makes put-call parity exact.

**Random numbers.** Philox random numbers with a fixed seed keep prices
smooth in the parameters. SPX and VIX at the same maturity see the same
variance paths.

**Speed settings.** Both pricers take optional `paths` (default 32768) and
`steps_per_year` (default 1000) arguments.

## Joint SPX + VIX fit

`fit_dmr_spx_vix` in [qf_vix_joint](VIX_JOINT.md) fits all twelve
parameters, except that a parameter whose lower bound equals its upper
bound is held at that value. Positive parameters move on a log scale.
`dmr_spx_vix_residuals` returns the three residual blocks.

The CLI mode is `dmr`, and its parameter lines take twelve values:

```
fpm run --profile release vix_joint_fit -- dmr 4096 < fixtures/vix_joint_skewed_dmr.txt
```

The fixture holds ρ12 = 0 and frees the other eleven parameters, with
α, β ∈ [½, 1] (the results below). Widen the upper bounds to 1.5 to let
the fit go past lognormal.

### Skewed market

The skewed market of [VIX_JOINT.md](VIX_JOINT.md) combines SPX options from
Heston (v0 = 0.05, κ = 2.5, θ = 0.045, σ = 0.7, ρ = −0.7) with an upward VIX
smile, Black-76 vol 0.9 + 0.8 ln(K/F). The run used 4096 paths with OpenMP:

```
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- dmr 4096 < fixtures/vix_joint_skewed_dmr.txt
```

| fit | v0 | v′0 | κ1 | κ2 | θ | η1 | η2 | α | β | ρ1 | ρ2 | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SPX only | 0.0481 | 0.0572 | 4.43 | 10.0* | 0.0444 | 0.93 | 3.15 | 0.59 | 0.76 | −0.63 | −0.46 | 2.8e−5 | 8.3e−3 | 0.041 |
| joint | 0.0485 | 0.0423 | 2.79 | 0.70 | 0.005* | 2.50 | 0.28 | 1.0* | 0.93 | −0.79 | −0.24 | 1.2e−3 | 4.2e−3 | 0.011 |

\* at a bound. ρ12 is held at 0.

**The joint fit did not converge.** It stopped at the 100-iteration limit
(status 6), with θ at its lower bound and α at 1.

VIX implied vols at five strikes:

| T | K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|---|
| 0.05 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.05 | joint DMR | 1.03 | 1.06 | 1.08 | 1.09 | 1.10 |
| 0.13 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.13 | joint DMR | 0.87 | 0.91 | 0.95 | 0.99 | 1.02 |

- **The VIX smile slopes up but is too flat.** The joint fit pushes α to
  1, the double lognormal case. Even so, from 0.85F to 1.5F its smile
  rises only a sixth (T = 0.05) to a third (T = 0.13) as much as the
  quoted smile. The low-strike vols are far too high at T = 0.05.
- **Where the fit lands.** It puts the work into the fast factor, with large
  η1 and ρ1 = −0.79. The slow factor becomes a nearly deterministic level
  (η2 = 0.28), decaying toward a θ pinned at its lower bound. Over
  the half-year of quotes, θ matters only through that decay.
- **Compared with other models.** The VIX-option rmse of 0.011 is better
  than Heston (0.019), rough Bergomi (0.014) and lifted rough Heston
  (0.013). It is worse than 3/2 (0.0089), quadratic rough Heston (0.0077),
  SVVJ (0.0050) and SVCJ (0.0043). The SPX cost, 1.2e−3 of spot, is
  typical of the table.
- **Caveat.** The SPX strip and the VIX options
  of this market disagree (see [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md)),
  so no model fits both. Gatheral's original fits used market quotes. A
  fair verdict on DMR needs a fit to real quotes.

## Verification

`test/test_dmr.f90` takes about 2 minutes at release.

- **VIX² coefficients.** c0 + c1 v0 + c2 v′0 equals the window average of
  E[v] to 1e−10. This holds for κ1 far from κ2, κ1 = κ2, and κ1 = κ2 + 1e−9.
- **η1 = η2 = 0.** The variance is deterministic. Against closed forms in
  the forward variance, to 2e−4 (the scheme's O(dt) drift error at 20,000
  steps a year):
  - the VIX future equals √(1e4/τ ∫E[v]);
  - SPX options equal Black–Scholes on ∫E[v].
- **Heston limit.** With η2 = 0, v′0 = θ and α = ½, the model is Heston,
  with v0 = θ = 0.04, κ = 3, σ = 0.4, ρ = −0.7. Against the Heston pricers
  (COS and the Laplace / chi-square VIX formulas), with 65,536 paths and
  2000 steps a year:
  - SPX options at five strikes, T = 0.25: four within 0.7 standard errors
    and the 115 call within 2.7 (4.6e−4 on a price of 0.157);
  - the VIX future at T = 0.1: 19.4138 against 19.4129 (1.7 standard
    errors);
  - four VIX options: all within 2 standard errors.
- **Parity and reproducibility.** SPX put-call parity holds to 1e−11 and VIX
  parity to 1e−10. Repeated runs are identical bit for bit.
- **VIX smile.** At T = 0.1, VIX implied vols at 0.9, 1, 1.2 and 1.5 F are:
  - α = β = 1: 0.545, 0.562, 0.595, 0.633 (slopes up);
  - α = β = ½, with the same local vol-of-vol at v0: 0.590, 0.569, 0.536,
    0.493 (slopes down).
- **α = 3/2.** In a one-factor case (η2 = 0, v′0 = θ, η1 = 6), the model's
  prices at T = 0.1 are compared with an independent log-Euler simulation
  of v at 10,000 steps a year (100,000 paths):
  - the VIX future: 19.778 against 19.781 ± 0.009;
  - calls at 20 and 26: within 1 and 1.5 standard errors.

  The VIX smile is much steeper than at α = 1 with the same local
  vol-of-vol at v0: from F to 1.5F, 0.448 → 0.605 against 0.457 → 0.495.
- **Joint recovery.** A small market is priced by the model: two SPX
  expiries, two futures and two VIX expiries, with 4096 paths. The
  residuals vanish at the truth. From a start about 3% off, with α, β and
  ρ12 held, the fit recovers the other nine parameters to rmse 3e−15 in 8
  iterations, at full rank.
