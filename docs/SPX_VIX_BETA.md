# Joint SPX + VIX fit with an elasticity on the index

[Back to features](FEATURES.md)

Joint SPX/VIX models put the stochastic volatility on log SPX. `spx_vix_beta`
adds a CEV elasticity β on the index to the quintic OU model
([QUINTIC_OU](QUINTIC_OU.md)):
- **β = 1** is the usual log model.
- **β = 0** makes the normal, or absolute, volatility of the index the
  stochastic factor.

It then fits SPX options, VIX futures and VIX options jointly with β fixed
at 1, fixed at 0, or free. `--model heston` does the same with a Heston
variance in place of the quintic OU volatility. The daily-data side of the question is in
[SPX_RETURN_FORM](SPX_RETURN_FORM.md).

## Model

With Y_t = S_t/F(0,t), the index over its forward:

    dY/Y = σ_t dB,   σ_t = g0(t) p(X_t) Y_t^(β−1),   B = ρW + √(1 − ρ²) W′,
    p(x) = a0 + x + a3 x³ + a5 x⁵,   dX = −κX dt + η dW,   X_0 = 0,

- **X.** κ = (½ − H)/ε and η = ε^(H−½).
- **g0.** g0(t)² = ξ0(t)/E[p(X_t)²], with ξ0(t) = ξ∞ + (ξ0 − ξ∞)e^(−k_ξ t).
- **Y.** Y^(β−1) is evaluated with Y clamped to [0.25, 4].
- **σ is signed,** as in the quintic model, so the effective spot–volatility
  correlation flips where p(X) < 0.
- **The bounds** default to β ∈ [−4, 2] (`--beta-lo`, `--beta-hi`).
  - β < 0 makes the index's normal volatility fall as the index rises.
  - The daily leverage slope of VIX on SPX returns (−4.3) would imply
    β ≈ −3.3 if the level effect were the only spot–vol link.
  - `--beta-lo 0` leaves the leverage effect to ρ alone.
- **The floor on Y matters for β < 0.** Volatility then explodes as the index
  falls, so without the clamp the index could reach 0, where the log
  contract, and so the VIX, is infinite. With the clamp the VIX is finite,
  but at negative β it is partly set by paths that crash to the floor at 0.25.

**Heston variance** (`--model heston`):

    dY/Y = √v Y^(β−1) dB,   dv = κ(θ − v) dt + σ_v √v dW,   v_0 given.

β = 1 is Heston. β = 0 is "arithmetic Heston": dY = √v dB, so
dS = F(0,t)√v dB and √v F(0,t) is the index's normal volatility in index
points. The parameters
are ρ, v0, κ, θ, σ_v and β.

## Pricing

- **SPX options.**
  - **Simulation.** Monte Carlo on (X, ln Y) with fixed counter-based
    normals and antithetic pairs. X moves by its exact Gaussian transition.
  - **Itô term.** The W part of ∫σ dB uses Itô's formula on P(x) = ∫₀ˣ p,
    as in `qf_quintic_ou`.
  - **Time grid.** Steps start at 1e−7 and grow geometrically to 1/365,
    because g0 falls steeply within about a0²/η² of t = 0.
  - **Control variate.** Y_T, whose mean is 1.
- **Heston paths.** v moves by Andersen's QE scheme. The W part of ∫σ dB
  is (Δv − κθ Δt + κ∫v dt)/σ_v, times Y^(β−1) at the start of the step.
- **VIX.** VIX_T² = 1e4/τ ∫_T^(T+τ) E_T[σ_u²] du.
  - **β = 1:** the quintic closed form, a polynomial in X_T. For Heston,
    VIX² = θ + (v_T − θ)(1 − e^(−κτ))/(κτ).
  - **Otherwise** the VIX depends on (X_T, ln Y_T). It comes from the
    backward equation for the expected integrated variance,

        u_s − κx u_x + ½η² u_xx + ½σ²(u_ll − u_l) + ρησ u_xl + σ² = 0,   u(T + τ) = 0,

    solved by Douglas ADI on an 81 × 121 grid in (x, ln y), ln y from −1.8
    to 0.7 (below the clamp at ln 0.25 = −1.39), with 60 steps over τ. The result is interpolated at each path's state. In the β-free fit
    the solver is used at every β, including β = 1, so the objective is
    smooth in β.
- **Fit.** Levenberg–Marquardt on residuals scaled by tolerances:
  - SPX price error over vega, in units of 0.2 vol points;
  - VIX futures in units of 0.05;
  - VIX option price error over the market Black-76 vega, in units of
    1.5 vol points.

  The Heston fits use 32,768 paths and the reported errors are recomputed
  with 131,072; the quintic fits use the defaults, 16,384 and 65,536.

```
fpm run --profile release spx_vix_beta -- fixtures/vix_joint_20261218.txt --check
```

The full run (β = 1, β = 0, the β-free fit from three starts: 0.25 from C,
0.75 from A and −2 from C, and the checks) takes about an hour.
`--check-beta b` runs only the nested VIX check at the `--start` parameters
with β = b (quintic) or at fit B with β = b (Heston). `--start` and `--start-c` give 10 starting values
for the β = 1 and β = 0 fits.

## Checks

- **β = 1 against `qf_quintic_ou`.** The Monte Carlo VIX futures match the
  closed form within 0.04. On smooth parameters, the SPX prices match the
  library's conditional Monte Carlo within about 1 percent.
- **The VIX solver against nested Monte Carlo.** 20,000 inner paths of 240
  steps, at 15 states (X_T at −2 … 2 standard deviations, Y_T = 0.9, 1,
  1.1):
  - **Moderate parameters** (β = 0, a0 = 1, a3 = a5 = 0): within 0.05 VIX
    points at every state.
  - **β = 1 at fitted parameters:** within about 0.5 points.
  - **β = −1.1 (fit B):** within 1–3 standard errors, at most 0.6 VIX
    points.
  - **The ln y range.** The first version stopped at ln y = −1 (Y = 0.37).
    That was fine for β ≥ 0 at moderate vol-of-vol, but at β = −2 it gave
    less than half the nested VIX: with negative β the expectation is
    dominated by paths that fall toward the clamp. Extending the grid to
    −1.8 fixed this. It also moved the β = 0 quintic fit (objective 912 to
    815, though that run also used fewer fit paths), whose solver had been
    1–2 points low at ±2 sd.
  - **Grid.** Results are stable under finer grids (161 × 161 against
    81 × 81 at β = −2 changes the VIX by under 0.6 percent).
- **Heston.**
  - **β = 1:** the Monte Carlo SPX prices match the `qf_heston` closed form
    within a few tenths of an index point; the largest gap is 1.5 percent,
    on the deepest out-of-the-money puts at the middle expiry.
  - **VIX solver against nested QE Monte Carlo** at 15 states (v_T from
    0.25θ to 3θ): within one standard error (about 0.1 VIX points) at β = 0,
    and within one or two at the fitted β = −0.76.
  - **At β = −2** (with the β = 0 fit's other parameters) the nested
    standard errors reach 8 VIX points, because a few inner paths crash to
    the clamp; the solver is within about two standard errors at most
    states.
- **Two cheaper VIX methods were tried and dropped.**
  - A first-order expansion in ln Y explodes on paths with large X when the
    vol-of-vol is high.
  - Regressing each path's realized variance over the next 30 days on the
    state was too noisy at the fitted vol-of-vol.
- **A bug found along the way.** The library's `quintic_price_strip` was
  badly biased at small a0 on a uniform grid. It now uses the same graded
  steps; see [QUINTIC_OU](QUINTIC_OU.md).

## Results, 2026-12-18

The fixture has 27 SPX options (three expiries, 1–3 months), 4 VIX futures
and 20 VIX options (two expiries). β is free in [−4, 2].

**Quintic OU** (errors recomputed with 65,536 paths):

| Fit | β | ρ | H | Objective (fit) | SPX | VIX futures | VIX options |
|---|---|---|---|---|---|---|---|
| A: log SPX | 1 | −0.78 | −0.13 | 1138 | 0.44 vol pts (3.5 index pts) | 0.16 | 12.6 vol pts |
| C: normal SPX | 0 | −0.85 | 0.25 | 815 | 0.50 vol pts (3.7) | 0.13 | 9.4 vol pts |
| B1: from C, β 0.25 | −0.44 | −0.93 | 0.26 | 733 | 0.65 (fit paths) | 0.12 | 7.3 |
| B2: from A, β 0.75 | **−1.11** | −0.78 | −0.45 | **429** | 0.76 vol pts (5.2) | 0.10 | 4.2 vol pts |
| B3: from C, β −2 | −1.34 | −0.99 | −0.45 | 1360 | 1.30 (fit paths) | 0.26 | 3.2 |

- **β goes negative from every start,** and the best fit (β = −1.11)
  lowers the objective 62 percent against β = 1 and 47 percent against
  β = 0.
- **The gain is all in the VIX options:** 12.6 vol points at β = 1, 9.4 at
  β = 0, 4.2 at β = −1.1, against 1–2 point spreads. SPX gets worse, from
  0.44 to 0.76 vol points.
- **β is not well identified.** The three starts end at −0.44, −1.11 and
  −1.34 with very different objectives, so the surface has several local
  minima. In the best fit H is at its lower bound of −0.45 and a3 = a5 = 0,
  so p(x) = −2 + x: an OU volatility (Stein–Stein-like) with the level
  effect doing the work the quintic terms did at β = 1.
- **The VIX smile's term structure is now roughly fitted:**

| VIX strike (expiry) | market | β = 1 | β = 0 | β = −1.11 |
|---|---|---|---|---|
| 16 (1 month) | 55.3 | 54.0 | 55.9 | 52.4 |
| 19 (1 month) | 73.0 | 85.5 | 82.3 | 76.6 |
| 26 (1 month) | 105.1 | 114.5 | 112.8 | 108.3 |
| 40 (1 month) | 152.3 | 144.9 | 145.2 | 144.7 |
| 16 (2 months) | 51.8 | 21.5 | 40.0 | 52.8 |
| 19 (2 months) | 68.0 | 57.5 | 59.4 | 69.2 |
| 30 (2 months) | 105.0 | 92.2 | 93.3 | 100.0 |
| 40 (2 months) | 128.1 | 107.2 | 109.0 | 119.0 |

  The second-expiry downside, which no β ≥ 0 fit could reach (21.5 and 40.0
  against 51.8 at the 16 strike), is matched.

**With the bound at 0** (the earlier run, `--beta-lo 0`, 32,768 fit paths
and the shorter ln y grid), β went to 0 from both starts and lowered the
objective 21 percent (VIX options 11.9 to 9.6 vol points).

## Results with a Heston variance, 2026-12-18

Errors recomputed with 131,072 paths:

| Fit | β | ρ | v0 | κ | θ | σ_v | Objective (fit) | SPX | VIX futures | VIX options |
|---|---|---|---|---|---|---|---|---|---|---|
| A: Heston | 1 | −0.74 | 0.001 | 20.2 | 0.048 | 2.48 | 2533 | 0.86 vol pts (8.2) | 0.49 | 15.4 vol pts |
| C: arithmetic Heston | 0 | −0.71 | 0.001 | 27.5 | 0.039 | 2.42 | 1713 | 0.68 vol pts (6.5) | 0.47 | 11.4 vol pts |
| B: β free in [−4, 2] | **−0.76** | −0.78 | 0.001 | 30.0 | 0.035 | 1.63 | **970** | 0.80 vol pts (6.8) | 0.15 | 8.1 vol pts |

- **All three starts reach the same fit,** β = −0.756, so here β is well
  identified. The objective falls 62 percent against Heston and 43 percent
  against arithmetic Heston.
- **The gain is in the VIX futures and options:** futures 0.47 to 0.15,
  options 11.4 to 8.1 vol points. SPX is slightly worse than at β = 0
  (0.80 against 0.68) but better than Heston.
- **The level effect replaces vol-of-vol.** σ_v falls from 2.4 to 1.6; κ is
  at its upper bound of 30 and v0 at its lower bound of 0.001, the usual
  Heston joint-fit failure.
- **The VIX smile:**

| VIX strike (expiry) | market | Heston | β = 0 | β = −0.76 |
|---|---|---|---|---|
| 16 (1 month) | 55.3 | 49.4 | 48.5 | 60.4 |
| 21 (1 month) | 82.5 | 108.6 | 106.3 | 98.4 |
| 40 (1 month) | 152.3 | 124.4 | 135.7 | 136.0 |
| 16 (2 months) | 51.8 | 40.9 | 46.0 | 56.6 |
| 40 (2 months) | 128.1 | 93.7 | 105.9 | 116.7 |

- **With the bound at 0** (the earlier run, shorter ln y grid), β went to 0
  from both starts and lowered the objective 32 percent.

## Assessment

- **Your question: model SPX with normal volatility instead of log.** The
  quotes go further than normal. With correlated stochastic volatility and
  β free in [−4, 2], the fitted β is negative in both families: −0.76 for
  Heston (every start) and −0.4 to −1.3 for the quintic model (best −1.11).
  The normal vol falls as the index rises.
- **It agrees with the daily data in sign, not size.** The leverage slope
  implies β ≈ −3.3 if the level effect were the only channel; with ρ
  carrying most of the leverage, the options want about a third of that.
- **The VIX options improve most.** The best quintic fit cuts the VIX option
  error from 12.6 to 4.2 vol points and reaches the second-expiry downside
  smile; Heston gets to 8.1. SPX errors rise somewhat (quintic 0.44 to 0.76
  vol points).
- **Cautions.**
  - One snapshot.
  - At negative β the VIX depends on the clamp Y ≥ 0.25 (see Model).
  - The quintic β is poorly identified (several local minima), and the best
    fit has H and a0 at their bounds.
- **Not done:**
  - other dates, where `tools/yahoo_vix_joint_input.py` builds the input;
  - sensitivity to the clamp (0.25);
  - a β-elastic version of two-factor Bergomi or PDV.
