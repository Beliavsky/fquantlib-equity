# Rough instantaneous squared VIX: term structure (step 1)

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
w = (1 − e^{−κτ})/(κτ). The option-pricing step (σ_V, σ_θ and the jumps) is
not implemented.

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

## Verification

`test/test_risvix.f90`:

| check | result |
|---|---|
| E_{α,β}(−x) against 260-digit mpmath series, α 0.55 to 1, β ∈ {1, 2, α}, x 0.3 to 25 (60 values) | 4.1e−11 relative; β = 2: 8.9e−14 |
| α = 1 against e^{−x} and (1 − e^{−x})/x | 8e−14 |
| recurrence E_{a,b}(z) = 1/Γ(b) + z E_{a,a+b}(z) | 1.3e−13 |
| per-date state fit at the true (α, κ) | 4e−16 |
| synthetic 300-date panel, α = 0.82, κ = 5.5 | α to 1e−6 and κ to 1e−5, level MSE 8e−16; the Markovian fit is 4e12 times worse |

The contour rule is limited to about 5e−11 near the branch cut as α → 1 when
β ≤ 1; a numpy scan up to α = 0.9999 stays below that bound. For β = 2 it is
1e−13. The term structure uses only β = 2.
