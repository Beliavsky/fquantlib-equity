# Rough instantaneous squared VIX: term structure and VIX options

`qf_risvix` implements step 1 of the rough instantaneous squared VIX
(RISVIX) model of Yang, Su and Horvath, arXiv
[2611.07120](https://arxiv.org/abs/2611.07120). V is the instantaneous
squared VIX, and it follows a Volterra equation with kernel
K(t) = t^{α−1}/Γ(α), where ½ < α ≤ 1 and H = α − ½:

    V_t = V_0 + ∫ K(t−s) [κ(θ_s − V_s) ds + σ_V √V_s dB_1 + dJ],   dθ = σ_θ √θ dB_2.

At the valuation date the squared VIX over a horizon τ is

    VIX²(τ) = w(τ) V_0 + (1 − w(τ)) θ_0,   w(τ) = E_{α,2}(−κ τ^α).

The term structure depends only on (α, κ) and that date's states (V_0, θ_0).
At α = 1 it is the Markovian model of Luo, Zhang and Zhang (2019), with
w = (1 − e^{−κτ})/(κτ). Step 2, VIX futures and options, is described in
[VIX futures and options](#vix-futures-and-options-step-2).

## Numerics

- **Mittag–Leffler** `risvix_ml(α, β, x)` = E_{α,β}(−x). It uses the power
  series for x ≤ 1. Otherwise it evaluates the Laplace inversion
  (1/2πi) ∫ e^s s^{α−β}/(s^α + x) ds on Weideman's optimized Talbot contour
  with 40 nodes.
- **Per-date states.** For given (α, κ), each date's (V, θ) ≥ 0 is found by
  `risvix_state_fit`. It starts from nonnegative least squares on VIX², which
  is linear in the states, then runs projected Gauss–Newton (Levenberg–
  Marquardt) on VIX levels.
- **Common parameters.** `risvix_term_fit` minimizes the profiled sum of
  squared level errors over (α, log κ), with a 26 × 61 grid and then
  Nelder–Mead. `fix_alpha = 1` gives the Markovian benchmark.
- **Errors.** `risvix_curve_mse` gives the level, slope and curvature MSE.
  Slopes and curvatures are the paper's divided differences in τ (years).

## CLI

```sh
fpm run --profile release risvix_term_fit -- spy_gspc_vix_indices.csv [start [end [series.csv]]]
```

- **Input columns.** VIX9D, VIX, VIX3M and VIX6M, with VIX1Y used if present.
  The horizons are 9, 30, 93, 183 and 365 calendar days.
- **Output.**
  - Both fits.
  - The level, slope and curvature MSE, with the reduction from α = 1, on all
    dates and on dates with VIX ≥ 25.
  - The profile: level MSE with α held at 0.55 to 1.
  - Optionally, a per-date series of fitted VIX and states.
- **Run time.** The full 2011–2026 sample (4,011 dates) takes about 40 s.

## Results on `spy_gspc_vix_indices.csv`

These use four horizons. VIX1Y is not in the file; the paper also used it.
MSE is in VIX points².

| sample | dates | α (H) | κ | κ at α = 1 | level MSE (α = 1) | reduction: level / slope / curvature |
|---|---|---|---|---|---|---|
| 2011-01 – 2026-12 | 4011 | 1.000 (0.50) | 8.40 | 8.40 | 0.345 (0.345) | 0 / 0 / 0 |
| 2011-01 – 2017-12 | 1760 | 1.000 (0.50) | 5.24 | 5.24 | 0.263 (0.263) | 0 / 0 / 0 |
| 2018-01 – 2025-06 (paper's sample) | 1883 | 0.924 (0.42) | 9.36 | 11.34 | 0.405 (0.409) | 0.9% / 1.7% / 2.5% |
| 2020-01 – 2020-06 (COVID) | 125 | 0.689 (0.19) | 13.62 | 27.48 | 0.940 (1.145) | 17.9% / 4.0% / 6.2% |
| 2025-07 – 2026-12 | 368 | 0.751 (0.25) | 2.32 | 6.26 | 0.101 (0.111) | 9.1% / 9.1% / 12.1% |

The paper reports, with VIX1Y included:

| sample | α | level / slope / curvature reduction |
|---|---|---|
| 2018–2025 | 0.894 | 10.4% / 17.2% / 13.2% |
| first half of 2020 | 0.705 | 17.6% / 41.1% / 46.6% |

- **COVID matches the paper.** α and the level gain agree closely.
- **2018–2025 is weaker here.** α is close to the paper's, but the gains are
  small.
- **No roughness before 2018.** On 2011–2017, and on the full sample, the
  profile in α decreases monotonically to α = 1, so the Markovian model is
  best.
- **Flat profile on the paper's sample.** On 2018–2025 the level MSE is
  0.405–0.409 for α between 0.85 and 1.
- **Roughness appears in some periods.** It shows in stressed and recent
  periods (2020, and mid-2025 onward). With common parameters across all
  dates, it is not a stable feature of the term structure.
- **Possible role of VIX1Y.** The smaller slope and curvature gains here may
  come from the missing one-year horizon. In this model memory mostly shapes
  the long end, so a 1-year point would weigh more on the fit of α.

## VIX futures and options (step 2)

The remaining parameters set the distribution of future VIX:

- σ_V and σ_θ, the volatilities of V and of its mean level θ;
- λ and μ, the intensity and mean size of exponential up-jumps in V.

All are in decimal variance units, and τ0 = 30/365. The paper's
Theorem 3.2 gives E[e^{uX}] = exp(φ + χ1 V0 + ψ2 θ0) for X = VIX²_{T,τ0}. ψ1
solves a Riccati–Volterra equation with the resolvent
R(x) = κ x^{α−1} E_{α,α}(−κ x^α). ψ2 solves a Riccati ODE, and χ1 and φ are
integrals of ψ1.

- **ψ1.** It uses product trapezoid integration on the graded grid
  s_i = T (i/n)³, with n = max(64, T × steps_per_year) and 365 steps a year
  by default. The weights of the piecewise-linear ψ1² against the singular R
  are exact, through F0(x) = ∫₀ˣ R = 1 − E_{α,1}(−κx^α) and
  F1(x) = ∫₀ˣ yR = x(E_{α,2} − E_{α,1})(−κx^α). The implicit node is a
  quadratic, solved in closed form.
- **Why a graded grid.** For large |u|, ψ1 has a fast transient at s = 0 and
  then decays like 1/s. A uniform grid is unstable there: at 365 steps a year
  it is wrong from ξ ≈ 800 and blows up past 2,000. The graded grid is
  accurate to 1e−4 or better out to ξ = 9,600 with 64 points.
- **ψ2, χ1 and φ.**
  - The linear part u·a(s) of ψ1 is integrated exactly.
  - The rest uses the trapezoid rule, with first-panel weights exact for
    c0 + c1 s^α.
  - ψ2 uses the implicit trapezoid rule, again a quadratic.
- **Prices.** The density of X comes from a COS expansion, 256 terms by
  default. The range is the mean ± 10 standard deviations, with the jump tail
  added; the first two cumulants are closed form up to one quadrature
  (`risvix_cumulants`). The expansion needs the transform only on the
  imaginary axis, where it is always finite. The density is integrated
  against the payoff by Gauss–Legendre:
  - future = 100 E√X;
  - calls = e^{−rT} 100 E(√X − K/100)⁺;
  - puts by parity.

  The paper inverts a Laplace transform with the complex erfc instead.
- **Convergence.** |f(iξ)| decays only like about ξ^{−1.2}: the density of
  VIX² has a singular point. COS therefore converges algebraically, but 256
  terms already agree with 1,024 to 5e−6 VIX points.
- **Calibration.** `risvix_option_fit` fits (σ_V, σ_θ, λ, μ) to one date's
  VIX options, with α and κ held and the states (V0, θ0) given. Parameters
  with lower = upper are held. The free ones move on a logistic scale
  inside their bounds, by Nelder–Mead on the price RMSE.

```sh
fpm run --profile release risvix_vix_options -- [terms [steps_per_year]] < fixtures/risvix_vix_options_synthetic.txt
```

The input gives:

- α and κ, from `risvix_term_fit`;
- either `state V0 θ0`, or `indices VIX9D VIX VIX3M VIX6M` (the states are
  then fitted at α and κ);
- start, lower and upper (σ_V, σ_θ, λ, μ);
- the VIX option quotes.

The output is the fit, then each option's quote, model price, error and the
Black vols of both on the model future.

**Known weakness.** V has √V diffusion, so the vol of VIX falls as VIX
rises. The fixture's parameters (σ_V = 0.6, σ_θ = 0.3, λ = 2.5, μ = 0.015)
give Black vols of 0.90–0.92 across strikes at 1 month. At 2 months they
slope down from 0.86 to 0.69, while market VIX smiles slope up. Only the
jumps lift the right wing. The paper's option errors, about 0.75 points RMS
with global parameters, are consistent with this.

## Verification

`test/test_risvix.f90`:

| check | result |
|---|---|
| E_{α,β}(−x) against 260-digit mpmath series, α 0.55 to 1, β ∈ {1, 2, α}, x 0.3 to 25 (60 values) | 4.1e−11 relative; β = 2: 8.9e−14 |
| α = 1 against e^{−x} and (1 − e^{−x})/x | 8e−14 |
| recurrence E_{a,b}(z) = 1/Γ(b) + z E_{a,a+b}(z) | 1.3e−13 |
| per-date state fit at the true (α, κ) | 4e−16 |
| synthetic 300-date panel, α = 0.82, κ = 5.5 | α to 1e−6 and κ to 1e−5, level MSE 8e−16; the Markovian fit is 4e12 times worse |
| transform with no vol or jumps against exp(u × closed-form mean) | 2e−16 |
| rough (α = 0.72) with jumps: mean and variance from finite differences of log f against the closed-form mean and the quadrature variance | mean 3e−7; variance 2.6e−4 at 365 steps a year, 4.3e−6 at 2,920 |
| α = 1 transform against RK4 of the Markovian Riccati ODEs, u up to 400i | 1.4e−5 |
| Markovian VIX future and 5 calls against Euler Monte Carlo of (V, θ, jumps), 100,000 paths | within 0.51 standard errors |
| COS 256 against 1,024 terms; transform grid 365 against 1,460 steps a year | 5e−6; 4e−4 VIX points |
| future at T = 0 against spot VIX; put–call parity | 0; 1e−12 |
| recovery of (σ_V, σ_θ, λ, μ) from 12 synthetic VIX options (α = 0.8, two expiries) | 4e−10 relative, 604 evaluations |

The contour rule is limited to about 5e−11 near the branch cut as α → 1 when
β ≤ 1; a numpy scan up to α = 0.9999 stays below that bound. For β = 2 it is
1e−13. The term structure uses only β = 2.
