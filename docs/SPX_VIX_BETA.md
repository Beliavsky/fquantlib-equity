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
- **The bounds** default to β ∈ [0, 2] (`--beta-lo`, `--beta-hi`). The
  leverage effect is left to the correlated volatility through ρ. β adds a
  dependence on the index level, and β = 0 is the strongest level effect
  allowed.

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

    solved by Douglas ADI on an 81 × 81 grid in (x, ln y) with 60 steps over
    τ. The result is interpolated at each path's state. In the β-free fit
    the solver is used at every β, including β = 1, so the objective is
    smooth in β.
- **Fit.** Levenberg–Marquardt on residuals scaled by tolerances:
  - SPX price error over vega, in units of 0.2 vol points;
  - VIX futures in units of 0.05;
  - VIX option price error over the market Black-76 vega, in units of
    1.5 vol points.

  The fits use 32,768 paths, and the reported errors are recomputed with
  131,072.

```
fpm run --profile release spx_vix_beta -- fixtures/vix_joint_20261218.txt --check
```

The full run (three fits, the β-free fit from two starts, and the checks)
takes about 40 minutes. `--start` and `--start-c` give 10 starting values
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
  - **β = 0 fit:** within one or two standard errors for abs(X_T) ≤ 1 sd.
    At ±2 sd the solver is 1–2 points (2–3 standard errors) below the nested
    value, so the fitted VIX wings may be slightly cheap.
  - **Grid.** Results are stable under finer grids (161 × 161, or 321 points
    in ln y, or 240 time steps).
- **Heston.**
  - **β = 1:** the Monte Carlo SPX prices match the `qf_heston` closed form
    within a few tenths of an index point; the largest gap is 1.5 percent,
    on the deepest out-of-the-money puts at the middle expiry.
  - **β = 0 fit:** the VIX solver matches nested QE Monte Carlo within one
    standard error (about 0.1 VIX points) at all 15 states (v_T from 0.25θ
    to 3θ).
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
and 20 VIX options (two expiries). Errors below are recomputed with 131,072
paths:

| Fit | β | ρ | Objective (fit) | SPX | VIX futures | VIX options |
|---|---|---|---|---|---|---|
| A: log SPX | 1 | −0.93 | 1161 | 0.37 vol pts (3.1 index pts) | 0.16 | 11.9 vol pts |
| B: β free in [0, 2] | 0.000 | −0.80 | 911 | 0.42 vol pts (3.3) | 0.14 | 9.6 vol pts |
| C: normal SPX | 0 | −0.81 | 912 | 0.42 vol pts (3.4) | 0.14 | 9.6 vol pts |

- **β goes to its lower bound of 0 from both starts** (β = 0.25 from C,
  0.75 from A). So the constraint binds: the quotes want a level effect at
  least as strong as the normal model's. The β = 0 fit lowers the objective
  by 21 percent.
- **The gain is in the VIX options.** Their error falls from 11.9 to 9.6 vol
  points. SPX is slightly worse (0.42 against 0.37 vol points), and the VIX
  futures slightly better.
- **Neither model fits the VIX smile.**
  - First expiry: both are 10–15 vol points too high between the 17 and 26
    strikes.
  - Second expiry: both are too low on the downside. At the 16 strike the
    market is 51.8, against 26.3 for β = 1 and 39.7 for β = 0.
  - β = 0 narrows the second-expiry downside gap most:

| VIX strike (expiry) | market | β = 1 | β = 0 |
|---|---|---|---|
| 16 (1 month) | 55.3 | 54.0 | 55.6 |
| 19 (1 month) | 73.0 | 85.7 | 82.8 |
| 26 (1 month) | 105.1 | 117.0 | 115.5 |
| 16 (2 months) | 51.8 | 26.3 | 39.7 |
| 19 (2 months) | 68.0 | 59.0 | 59.7 |
| 30 (2 months) | 105.0 | 94.4 | 94.0 |
| 40 (2 months) | 128.1 | 107.9 | 109.2 |

- **Parameters at their bounds.** a0 is at −2 in every fit, and a3 is at 5
  in the β = 0 fit. The quintic shape is being pushed to its limits, so
  these are constrained optima.

## Results with a Heston variance, 2026-12-18

| Fit | β | ρ | v0 | κ | θ | σ_v | Objective (fit) | SPX | VIX futures | VIX options |
|---|---|---|---|---|---|---|---|---|---|---|
| A: Heston | 1 | −0.74 | 0.001 | 20.2 | 0.048 | 2.48 | 2533 | 0.86 vol pts (8.2) | 0.49 | 15.4 vol pts |
| B: β free in [0, 2] | 0.000 | −0.74 | 0.001 | 25.7 | 0.040 | 2.17 | 1732 | 0.73 vol pts (7.0) | 0.43 | 11.8 vol pts |
| C: arithmetic Heston | 0 | −0.74 | 0.001 | 25.8 | 0.040 | 2.18 | 1732 | 0.73 vol pts (7.1) | 0.43 | 11.8 vol pts |

- **β goes to its lower bound of 0 from both starts again,** and the
  objective falls by 32 percent.
- **Every block improves,** unlike with the quintic model, where SPX got
  slightly worse:
  - SPX: 0.86 to 0.73 vol points;
  - VIX futures: 0.49 to 0.43;
  - VIX options: 15.4 to 11.8 vol points.
- **The usual Heston failure remains.** v0 is at its lower bound of 0.001
  in every fit, with κ of 20–26 and σ_v above 2. The fit buys VIX-option
  curvature with a near-zero starting variance and very fast mean
  reversion.
- **The VIX smile.** With β = 0 the upside wings rise further, closer to
  the market, but remain much too flat beyond 30:

| VIX strike (expiry) | market | Heston | arithmetic Heston |
|---|---|---|---|
| 16 (1 month) | 55.3 | 49.4 | 52.2 |
| 21 (1 month) | 82.5 | 108.6 | 105.8 |
| 40 (1 month) | 152.3 | 124.4 | 131.6 |
| 16 (2 months) | 51.8 | 40.9 | 48.0 |
| 40 (2 months) | 128.1 | 93.7 | 103.6 |

- **Compared with the quintic model,** arithmetic Heston is worse on SPX
  (0.73 against 0.42 vol points) and on the VIX futures, and about the same
  on VIX options (11.8 against 9.6).

## Assessment

- **Your question: model SPX with normal volatility instead of log.** On
  this snapshot the option quotes prefer it in both model families. With
  β ≥ 0 and correlated stochastic volatility, the fitted β is 0, not 1,
  for the quintic OU model and for Heston, from every start.
- **It agrees with the daily data.** The leverage slope and the Box–Cox fit
  both imply β well below 0 if the level effect were the only channel, so a
  bound at 0 binding is what they predict.
- **It does not solve the joint calibration problem.** The VIX option error
  is still about 10 vol points against spreads of 1–2. The term structure of
  the VIX smile (too steep at one month, too flat at two) is beyond this
  model at any β.
- **Not done:**
  - β below 0 (`--beta-lo -3`), since the bound binds in both models;
  - other dates, where `tools/yahoo_vix_joint_input.py` builds the input;
  - a β-elastic version of a model with a better VIX smile, such as
    two-factor Bergomi or PDV.
