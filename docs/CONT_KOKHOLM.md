# Cont–Kokholm: Lévy-driven forward variances

`qf_cont_kokholm` implements the framework of Cont and Kokholm ("A consistent
pricing model for index options and volatility derivatives", Mathematical
Finance, 2013):

- forward variances are exponentials of a Lévy process;
- the index is a Lévy process run at the clock those forward variances set.

Jumps in volatility give the upward VIX skew. Jumps in the index give the
SPX skew, and that skew is decoupled from spot–volatility correlation.

Parameters: `ck_parameters(xi0, xi_inf, xi_kappa, sigma_z, k, lambda_j,
eta_j, rho, lambda_s, mu_s, delta_s)`.

## The model

**Forward variances.** V^T_t is the forward variance of the 30-day window
[T, T + τ] as seen at t ≤ T. It is a positive martingale:

    V^T_t = V^T_0 exp(A^T_t − Φ_T(1) + Φ_{T−t}(1)),   A^T_t = ∫₀ᵗ e^{−k(T−s)} dZ_s,
    Z = σ_z W + exponential up-jumps at rate λ_j with mean η_j (η_j < 1),
    Φ_T(w) = ln E[e^{w A^T_T}]
           = σ_z² w² (1 − e^{−2kT})/(4k) + (λ_j/k)[ln(1 − η_j w e^{−kT}) − ln(1 − η_j w)].

- **Samuelson effect.** A shock moves nearby windows by its full size and
  far windows by e^{−k(T − t)} of it.
- **Upward jumps** in variance give the upward VIX skew.
- **Initial curve.** V^T_0 = (1/τ)∫_T^{T+τ} ξ0(u) du, with
  ξ0(u) = ξ∞ + (ξ0 − ξ∞)e^{−k_ξ u}.

**Index.** Time runs in 30-day periods [jτ, (j+1)τ) from 0, and the last
period is cut at the option maturity. On period j, the index is an
exponential Lévy process run at the clock V_j = V^{jτ}_{jτ}, the period's
forward variance fixed at its start:

    d ln S = σ_l √V_j dB + Merton jumps at rate λ_s V_j, log size N(μ_s, δ_s²), compensated,
    B = ρ W + √(1 − ρ²) W′,
    σ_l² = 1 − 2λ_s (e^{μ_s + δ_s²/2} − 1 − μ_s).

- **Normalization.** σ_l² is set so that one unit of clock carries one unit
  of log-contract variance. The model's index and VIX then agree at
  period starts: the 30-day log contract replicated from SPX options is the
  model's VIX².
- **Leverage.** ρ correlates the index's Brownian part with the variance
  driver's. Index jump intensity scales with variance.
- **The approximation.** A VIX expiry between period starts sees its own
  window V^T, which the index periods only approximate. Cont and Kokholm
  likewise identify VIX expiries with tenor dates.

This version is the one-factor specification:

- one Lévy driver for all forward variances;
- Merton index jumps that are independent of the variance jumps.

The paper's framework also allows multi-factor drivers and common jumps.

## Pricing

**VIX.** VIX_T = K0 e^{A/2}, where A = A^T_T and
K0 = 100 √(V^T_0) e^{−Φ_T(1)/2}.

- **Futures** are in closed form: K0 e^{Φ_T(1/2)}.
- **Options** come from the COS method (512 terms) on the characteristic
  function exp(Φ_T(iu/2)) of A/2. Puts are computed directly, and calls
  follow by parity on the closed-form future. Truncation uses the first,
  second and fourth cumulants.
- **E[VIX²]** = 1e4 V^T_0.

Interface: `ck_vix_future`, `ck_vix_option_strip`.

**SPX.** `ck_price_strip` runs a Monte Carlo over the variance driver,
exact in law.

- **Simulation, per period:**
  - The Brownian increment of W and its weighted integral to the next
    period start are drawn jointly.
  - The variance jumps are drawn with their times.
- **Pricing given a path.** Let C = Σ V_j Δt_j and
  I = Σ ρσ_l√V_j ΔW_j. Given the number n of index jumps, the log return is
  Gaussian, so the price is a Poisson series (weights Poisson(λ_s C)) of
  Black–Scholes prices with:
  - forward F exp(I − ρ²σ_l²C/2 + n(μ_s + δ_s²/2) − λ_s C (e^{μ_s+δ_s²/2} − 1));
  - variance (1 − ρ²)σ_l²C + nδ_s².
- **Smooth in every parameter.**
  - Variance jumps are drawn at a fixed reference intensity
    (`reference_intensity`, default λ_j) and reweighted by the likelihood
    ratio.
  - Jump sizes and times are fixed transforms of the random numbers.
  - The random numbers are fixed Philox draws.
- **Variance reduction.** Antithetic pairs flip the Gaussian signs.
  Regression uses three controls with known means: the likelihood ratio,
  the clock and the conditional forward. Collinear controls are dropped.
  Put-call parity holds exactly.

The clock is exact per period, so there is no time-step setting, only
`paths` (default 32768).

## Joint SPX + VIX fit

`fit_ck_spx_vix` fits all eleven parameters, except that a parameter whose
lower bound equals its upper bound is held. Positive parameters move on a
log scale. The SPX Monte Carlo draws variance jumps at a fixed reference
intensity: start's λ_j, or the geometric mean of λ_j's bounds when that is
0. The result reports it as `reference_intensity`.

The CLI mode is `ck`:

```
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- ck 4096 < fixtures/vix_joint_skewed_ck.txt
```

### Skewed market

This is the skewed market of [VIX_JOINT.md](VIX_JOINT.md): SPX options from
Heston, together with an upward VIX smile (Black-76 vol
0.9 + 0.8 ln(K/F)). The fits use 4096 paths with OpenMP.

| fit | ξ0 | ξ∞ | k_ξ | σ_z | k | λ_j | η_j | ρ | λ_s | μ_s | δ_s | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SPX only | 0.0492 | 0.0780 | 0.37 | 3.95 | 2.89 | 4.25 | 0.22 | −0.80 | 66.4 | −0.072 | 0.045 | 1.2e−4 | 0.056 | 0.070 |
| joint | 0.0652 | 0.0479 | 50* | 1.24 | 1.05 | 3.86 | 0.50 | −0.99* | 17.1 | −0.169 | 0.048 | 6.7e−4 | 2.8e−3 | 0.0047 |

\* at a bound.

- **The SPX-only fit** stopped at the 100-iteration limit (status 6). It
  cannot reproduce the Heston smiles exactly (1.2e−4 of spot), and with no
  VIX quotes its VIX block is far off.
- **The joint fit** converged in 20 iterations (status 0), with two
  parameters at bounds:
  - ρ = −0.99;
  - k_ξ = 50, which makes the initial forward curve nearly flat at ξ∞
    after a few days.

  The variance driver does the work. It jumps 3.9 times a year, each jump
  multiplying variance by e^{J} with J exponential of mean 0.50. The
  index jumps are about 17% down, at 17 per unit of clock, or roughly 0.8
  a year at this variance level.

VIX implied vols at five strikes:

| T | K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|---|
| 0.05 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.05 | joint CK | 0.75 | 0.86 | 1.04 | 1.22 | 1.42 |
| 0.13 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.13 | joint CK | 0.82 | 0.90 | 0.98 | 1.06 | 1.16 |

- **The VIX smile has the right shape.** At T = 0.13 it is within 0.06
  vol points everywhere. At T = 0.05 it is too steep in the wing:
  exponential jumps in log variance make the right tail of a short VIX
  heavier than the quotes have.
- **Against the other models on this market:**
  - **VIX options:** CK's error of 0.0047 is second only to staged SVCJ
    (0.0043), and ahead of SVVJ (0.0050), quadratic rough Heston
    (0.0077), 3/2 (0.0089) and DMR (0.011).
  - **SPX:** CK pays 6.7e−4 of spot, the lowest SPX cost of any model
    that fits the VIX smile this well. SVCJ pays 9.5e−4, SVVJ 1.4e−3 and
    quadratic rough Heston 2.0e−3.

  Variance jumps carry the VIX smile. Separate index jumps carry the SPX
  skew, so fitting one market costs less in the other. This is the
  decoupling Cont and Kokholm designed for.

## Verification

`test/test_cont_kokholm.f90` takes about 5½ minutes at release. It checks:

- **VIX against brute force.** A is sampled exactly, 400,000 times, as a
  Gaussian plus exponential jumps at uniform times. At T = 0.13:
  - the future: 20.1226 from the closed form against 20.1163 ± 0.0078;
  - calls at 16, 22 and 32: within 0.8 standard errors.

  E[VIX²] = 1e4 V^T_0 holds to 1e−14, and the future matches its closed
  form written out independently, to 1e−13.
- **Deterministic limit.** With σ_z = λ_j = ρ = 0:
  - VIX is 100√(V^T_0);
  - SPX options are Merton prices on the clock Σ V^{jτ}_0 Δt_j, to 1e−10.
- **SPX against an independent simulation of the index itself.** The test
  simulates, per period, the variance driver, a correlated Brownian index
  increment and Merton jumps at rate λ_s V, with its own random numbers
  (200,000 paths). The model's prices draw variance jumps at twice λ_j and
  reweight, which exercises the likelihood ratio. Five strikes at
  T = 0.25 agree within 1.7 combined standard errors.
- **SPX and VIX agree at a period start.** The forward 30-day log contract
  from τ to 2τ, replicated from the model's SPX strips, is 421.92. The
  model's E[VIX²_τ] is 421.76 (3.6e−4). The strips have 601 strikes, and
  the integral uses Simpson's rule on each side of the money. The first period's log contract
  matches 1e4 V^0_0 to 1e−4.
- **Parity and reproducibility.** SPX put-call parity holds to 1e−11, with
  reweighted jumps, and VIX parity to 1e−12. Repeated runs are identical
  bit for bit.
- **VIX smile.** At T = 0.1, implied vols at 0.85, 1, 1.15, 1.3 and 1.5 F
  are 0.598, 0.632, 0.679, 0.735 and 0.811: upward, from the variance
  jumps.
- **Joint recovery.** A small market is priced by the model: two SPX
  expiries, two futures and two VIX expiries, with 4096 paths. The
  residuals vanish at the truth. From a start a few percent off, with k_ξ
  and μ_s held, the fit recovers the other nine parameters to rmse 2e−15
  in 6 iterations, at full rank.
