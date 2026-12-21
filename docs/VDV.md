# VIX-derived volatility (VDV) model

`qf_vdv` implements the VIX-derived volatility model of Zaugg and Grzelak,
*The VIX-Derived Volatility Model: A VIX-first Joint SPX-VIX Framework*
(arXiv 2608.01479, August 2026). `vdv_fit` calibrates its LV-VIX version to
VIX futures, VIX options and SPX options.

## The model

- **The VIX is modeled first.** It follows a diffusion
  dX = μ(t, X) dt + σ(t, X) dW_X, with X in decimal units (0.17 for 17).
- **SPX variance is a function of the VIX.** dS/S = (r − q) dt + √v dW_S with
  v_t = ψ_t(X_t), and dW_S dW_X = ρ dt.
- **Consistency fixes ψ.** It must satisfy the VIX definition,
  Θ X_t² = E[∫_t^{t+Θ} v_u du | X_t], with Θ = 30 days. This gives the
  backward relation (2.8):
  ψ_t(x) = E[ψ_{t+Θ}(X_{t+Θ}) | X_t = x] − Θ(2x μ(t, x) + σ²(t, x)).
- **The terminal curve.** ψ on a terminal interval [T_F, T_F + Θ] determines
  ψ at all earlier times through that relation.
- **LV-VIX.** dX = k(θ_t − X) dt + σ_LV(t, X) X dW. Each piece is fitted to
  one market:
  - θ_t, piecewise constant, to the VIX futures, in closed form (appendix A.1);
  - σ_LV to the VIX options;
  - k and ρ to the SPX options.
- **Other processes, for checks.** Driftless GBM (section 2.3),
  Brennan–Schwartz dX = k(θ − X) dt + σX dW (example 2.1), and the VIX of the
  Heston model (section 2.7).

## Implementation

**VIX local volatility (`vdv_calibrate_lv`).**
- σ_LV is constant in time between option expiries. In x it is piecewise
  linear in log(K/F), with up to six nodes spanning each expiry's strikes, and
  flat outside them.
- The nodes are fitted expiry by expiry. The fit uses the forward equation for
  undiscounted VIX calls,
  c_T = ½ σ_LV² K² c_KK − k(θ − K) c_K − k c,
  solved by Crank–Nicolson with Rannacher start steps, with c(T, 0) = E[X_T]
  held at the future.
- The objective is Levenberg–Marquardt on vega-weighted price errors, with a
  small second-difference penalty.
- This is the mean-reverting Dupire relation (A.1) used directly. The paper
  instead applies (A.1) to a price surface interpolated by the Drimus–Farkas
  scheme (A.3)–(A.4). Both give a local vol that reprices the fitted quotes;
  the forward PDE avoids differentiating an interpolated surface.

**Coupling function (`vdv_build`).**
- ψ is held on a daily grid t_j = jh, h = Θ/30, by 401 nodes in log x.
  T_F is the last SPX expiry rounded up to the grid.
- **The terminal curve.** By default it is the exact grid solution of
  K ψ = Θx², where K f = ∫_0^Θ E[f(X_{T_F+τ}) | X_{T_F} = x] dτ is built
  column by column from backward PDEs (one dense 401 × 401 solve).
  - This makes the terminal curve consistent to rounding.
  - When X is time-homogeneous on the terminal interval, as LV-VIX is when no
    option expiry falls inside it, this ψ also satisfies the backward relation
    with ψ_{T_F} = ψ_{T_F+Θ}. That is condition i) of definition 2.3.
- **The paper's polynomial terminal curve** (section 2.5) is available with
  `polynomial=.true.`. It projects the integrated first and second moments of X
  on P1 and P2 with weights 1/x^k (2.18), then solves theorem 2.7's linear
  system for a0 + a1 x + a2 x².
  - That is exact only when X is a polynomial process.
  - For LV-VIX the linear drift keeps E[X] affine in x. But a local vol that
    varies with x makes E[X²] non-quadratic. On the synthetic LV-VIX of the
    test, the polynomial leaves a 4–5% consistency error. That error propagates
    unchanged to earlier dates, since the error at t is E[error(X_{T_F}) | X_t].
- **Before T_F,** the backward relation runs daily, one backward Kolmogorov
  PDE over Θ per grid date.
  - The term Θ(2xμ + σ²) is the PDE's own discrete generator applied to Θx².
    With the analytic expression, the mismatch at the grid ends spread inward
    over successive windows. With σ_LV ≈ 3 that put a 10–14% consistency error
    into the middle of the grid; with the discrete generator a time-homogeneous
    LV-VIX is consistent to 1e−13.
- **Negative ψ.** ψ is not guaranteed positive (section 2.2 of the paper). It is
  stored unfloored and floored at v = 10⁻⁴ only in the simulation. The share
  of negative values on the 0.5–99.5% range of X_{T_F} is reported.
- **The consistency check (`vdv_consistency`).** It solves
  E[∫_t^{t+Θ} ψ_u(X_u) du | X_t = x] by a backward PDE with ψ as source and
  compares the result with Θx². This is a deterministic version of the paper's
  procedure 1.

**SPX (`vdv_simulate`, `vdv_spx_prices`, `vdv_fit_rho`).**
- X is simulated by log-Euler with antithetic pairs. Each path stores
  A = ∫v dt and B = ∫√v dW_X at the SPX expiries.
- Given the X path, log S_T is normal. Each path therefore contributes a Black
  price with forward F e^{ρB − ρ²A/2} (normalized to the sample mean) and
  variance (1 − ρ²)A.
- ρ is fitted on the stored paths: a 41-point scan, then golden section, on
  vega-weighted price errors. k is scanned on a list.

## The paper's Heston example

The Heston check of section 2.7 (table 1) holds only after two corrections:

- **Θ is 1/12 there.** The paper's approximation a2 = 1.085647 is 1/B with
  Θ = 1/12, not with 30/365 (which gives 1.084453).
- **The exact coupling has two typos.** It should read
  ψ(x) = x²/B + θ(1 − 1/B), not Θ(1 − 1/B). From X² = Bv + c0 with
  c0 = θ(1 − B), the X dynamics are
  μ(x) = κ(θ − x²)/(2x) − ξ²B(x² − c0)/(8x³) and σ(x) = ξ√(B(x² − c0))/(2x);
  the paper's σ omits the √B.
- **Consequently the "Exact Values" row of table 1 is wrong.** Its a0 =
  −0.007137 is Θ(1 − 1/B). The paper's "Approximation" row, a0 = −0.003426,
  is the exact value θ(1 − 1/B). `qf_vdv` reproduces it to 7e−6.

## Verification (`test/test_vdv.f90`)

| Check | Result |
|---|---|
| GBM: terminal curve c x², c = σ²Θ/(e^{σ²Θ} − 1); ψ_0 = terminal curve; consistency at t = 0 | 9e−9; 2e−11; 4e−14 |
| Brennan–Schwartz: the paper's polynomial against the closed-form integrated moments of example 2.1; ψ_0 = terminal curve | 1.5e−4 (scaled); 3e−13 |
| Heston VIX (κ 2, θ 0.04, ξ 0.5, Θ = 1/12): a2, a0 against 1/B and θ(1 − 1/B) | 7e−6 |
| LV-VIX: E[X_T] and c(T, 0) equal the futures | 0 |
| LV-VIX: local vols recovered from model prices of 4 expiries × 15 strikes | vol RMSE 3.5e−7, nodes 6e−5 relative |
| Time-homogeneous LV-VIX: consistency at t = 0, 0.12, 0.24 | 1e−13 |
| LV-VIX with σ_LV and θ jumping at the expiries: consistency at X_0 and over the 0.5–99.5% range of X_t | 3.2e−3 (paper polynomial: 5.5e−2) |
| Monte Carlo against PDE: VIX future and 25 call at 0.2466 | 0.7 standard errors each |
| ρ recovered from model SPX prices | 1e−10 |

The remaining 0.2–0.3% inconsistency of the time-inhomogeneous LV-VIX comes
from coefficients that jump at the expiries between daily ψ nodes. It does not
shrink with finer grids in x or t inside each window.

## Results on 2026-12-18 quotes

The data are the Yahoo chains of
[CALIBRATION_2026_12_18.md](CALIBRATION_2026_12_18.md).

- **VIX:** spot 17.39. The 87 options and the four parity forwards (as
  futures) are those of `fixtures/terminal_dist_vix_20261218.txt`.
- **SPX:** the 27 options of the Heston joint fit
  (`fixtures/vix_joint_20261218.txt`), so the two models can be compared.
- **Settings:** 32,768 paths, 8 Monte Carlo steps a day. T_F = 0.2493 (the
  March SPX expiry), and T_F + Θ = 0.3315, before the April VIX expiry.

```
python tools\vdv_input.py fixtures\terminal_dist_vix_20261218.txt fixtures\vix_joint_20261218.txt fixtures\vdv_20261218.txt --vix-spot 17.39
build\gfortran_C983BD113DCA31CD\app\vdv_fit.exe detail < fixtures\vdv_20261218.txt
```

**The VIX side** barely depends on k:

| | Jan | Feb | Mar | Apr |
|---|---|---|---|---|
| Local-vol fit (PDE), vol points | 0.93 | 0.31 | 0.19 | 0.60 |
| Monte Carlo minus PDE fit, mean vol points (k = 48) | +0.6 | −1.4 | −1.8 | +0.5 |

- The Monte Carlo futures are within 0.06–0.07 vol points.
- The Monte Carlo VIX option vols differ from the PDE fit by 1.4–1.7 points
  RMS. That is log-Euler bias: it is 1.9–2.5 points at 2 steps a day.

**SPX by k:**

| k | ρ | SPX vol RMSE (points) | SPX price RMSE | ψ_0(x0) as vol | Negative ψ share | Consistency at t = 0 |
|---|---|---|---|---|---|---|
| 8 | −0.999 | 2.02 | 15.6 | 0.155 | 0.3% | 1.5e−3 |
| 12 | −0.999 | 1.70 | 13.2 | 0.159 | 0.3% | 4e−4 |
| 16 | −0.999 | 1.41 | 10.9 | 0.161 | 4% | 2.2e−3 |
| 24 | −0.999 | 1.13 | 7.7 | 0.163 | 12% | 5.5e−3 |
| 32 | −0.998 | 1.25 | 7.8 | 0.158 | 17% | 8.6e−3 |
| 48 | −0.859 | 1.04 | 8.1 | 0.129 | 24% | 1.4e−2 |

For comparison, the Heston joint fit prices the same 27 SPX options to 1.27
index points (Heston, weights 1 1 1, in CALIBRATION_2026_12_18.md).

### Findings

- **The VIX side works as the paper describes.** θ_t fits the futures exactly
  and σ_LV fits the VIX smiles to 0.2–0.9 vol points. Neither depends on the
  SPX parameters.
- **The SPX smile is too flat at moderate k.** Consistency pins the 30-day SPX
  variance to VIX² = 17.4%². The market's one-month ATM vol is 14.1%, so it
  needs a steep skew. Even with ρ at −0.999, the model's ATM vols are 1–2
  points too high and its put wing too low.
- **Larger k helps by raising the vol of v.** With the marginals of X held
  fixed, σ_LV grows with k, and so does the volatility of v = ψ(X). The SPX vol
  RMSE falls from 2.0 points at k = 8 to 1.1 at k = 24.
- **Large k makes ψ negative.** ψ goes below zero at low VIX: 12% of the
  values at k = 24 and 24% at k = 48. Those values are floored in the
  simulation, so its SPX variance is no longer consistent with the VIX. At
  k = 48 the term structure also breaks: ATM vol is too high in January
  (15.5% against 14.1%) and too low in March (15.5% against 16.6%).
- **Heston fits SPX much better here.** It prices SPX to 1.27 index points
  against 7.7 for the best consistent VDV fit, while also fitting the VIX
  futures and two VIX option expiries. Its fit puts v0 at its lower bound with
  κ = 16, a steep short-dated skew. The Heston fit sees only 20 VIX options on
  two expiries, while VDV reprices all 87 on four expiries exactly. So the
  comparison does not isolate the effect of the model structure.
- **This differs from the paper's figure 9.** There, k = 12 and ρ = −0.95 fit
  the April 2026 SPX surface well. On these December quotes, the same setup
  leaves 1.7 vol points of SPX error.
- **Possible extensions:**
  - a correlation that depends on the SPX return, which the paper suggests in
    section 4.3;
  - a VIX local vol with less mass at low VIX levels;
  - a lower Monte Carlo bias, by an exact or higher-order scheme for X.

## Files

| File | What it is |
|---|---|
| `src/qf_vdv.f90` | the model, the calibration and the Monte Carlo |
| `app/vdv_fit.f90` | the calibration CLI |
| `test/test_vdv.f90` | the checks above |
| `tools/vdv_input.py` | assembles the CLI input from the VIX and joint-fit inputs |
| `fixtures/vdv_20261218.txt` | input for 2026-12-18 |
