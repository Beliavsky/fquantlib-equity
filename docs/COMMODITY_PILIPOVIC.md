# Pilipovic two-factor model

[Back to features](FEATURES.md)

Pilipovic (1997, *Energy Risk*) models energy spot prices with mean
reversion in price levels, not logs. The spot price reverts to a long-run
level, and that level is itself a geometric Brownian motion.
`qf_pilipovic` implements the model, and `commodity_pilipovic` fits it and
the Schwartz–Smith model to the same futures panel and compares them.

## Model

    P:  dS = λ(L − S) dt + σ_S S dW_S
        dL = μ L dt        + σ_L L dW_L,            dW_S dW_L = ρ dt
    Q:  dS = (λL − κS) dt  + σ_S S dW_S*,           κ = λ + π
        dL = μ* L dt       + σ_L L dW_L*

- **Risk premia:** π is a premium on the short-term factor. μ* is the
  risk-neutral drift of L. They play the parts of Schwartz–Smith's λ_χ
  and μ*.
- **Futures:** the Q mean of S is linear in the factors:

      F(t, t + τ) = g(t_del) [A(τ) S + B(τ) L]
      A = e^{−κτ},   B = λ (e^{μ*τ} − e^{−κτ})/(κ + μ*)

  B is continuous at κ + μ* = 0. g = e^{s(t_del)} is an optional
  delivery-month seasonal (`--seasonal`).
- **Moments:** the first two moments are exact. The drift is linear and
  the volatility proportional to the level, so the moments solve linear
  ODEs (3 × 3 upper-triangular matrix exponentials for the second moments;
  see the module header).

## How it differs from Schwartz–Smith and Gibson–Schwartz

| | Schwartz–Smith / Gibson–Schwartz | Pilipovic |
|---|---|---|
| Mean reversion | in ln S | in S − L (levels) |
| Futures price | lognormal; ln F linear in the factors | F linear in (S, L); not lognormal |
| Futures volatility | depends only on maturity | depends on maturity and on S/L |
| Stationary spot (L fixed) | lognormal | inverse gamma: power-law right tail |
| Convenience yield | a separate Ornstein–Uhlenbeck factor | δ = r − λ(L/S − 1), the slope of the curve |
| Option prices | closed-form Black | no closed form (Monte Carlo) |
| Likelihood | exact Kalman filter | quasi-likelihood (below) |

- **Futures volatility.** The instantaneous volatility of ln F is

      σ_F² = [(Aσ_S S)² + 2ρ(Aσ_S S)(Bσ_L L) + (Bσ_L L)²]/(AS + BL)²

  It moves between σ_L (when L dominates) and σ_S (when S dominates). So a
  short-dated contract is more volatile when spot is above the long-run
  level. That is the model's one testable prediction beyond the term
  structure, and it comes with a mild smile.
- **Tail.** With L fixed, S/L is inverse gamma with shape 1 + 2λ/σ_S² and
  scale 2λ/σ_S².

## Estimation

The transition density is not Gaussian, but its first two moments are
exact.

- **Prediction:** given the filtered mean a and covariance P, the predicted
  mean is Φa. The predicted second-moment matrix is the exact
  second-moment map applied to aa' + P.
- **Measurement:** the log futures price,
  ln F = ln g + ln(AS + BL) + e, with e ~ N(0, me_j²) by contract column.
- **Update:** each price is linearized at the current state estimate
  (an extended Kalman filter with sequential scalar updates, so every
  update is relinearized).
- **Comparability:** the result is a quasi-likelihood of the log prices,
  so it can be compared with the exact Kalman likelihood of Schwartz–Smith
  on the same panel.
- **Fit:** BFGS from several starts, one of them seeded from the
  Schwartz–Smith fit, with sandwich standard errors.
- **Identification:** the scale of L is identified only through
  λ/(κ + μ*). The product λL/(κ + μ*) is what the futures pin down.

## The Quan and Guan (2023) paper

Quan and Guan, "A Monte Carlo simulation for the two-factor Pilipovic
model" (ICEA 2023), prompted this module. We do not implement their
procedure, for three reasons.

1. **Their "exact solution" (eqs. 5–6) is not the solution.** It treats
   (S, L) as the exponential of the matrix [[α(t), λt], [0, β(t)]]. That
   would hold only if the random exponents α and β were straight lines in
   t. The true solution involves the path of L:
   S_t = Φ_t (S_0 + λ∫Φ_s⁻¹ L_s ds).
   `test_pilipovic` shows the bias. With λ = 2, σ_S = 0.6, σ_L = 0.3,
   ρ = 0.3 and μ = 0.05, the exact E[S_1] is 3.9804. Eq. 6 gives 3.8879
   (se 0.0031), 30 standard errors low. Their eq. 7, used step by step in
   250 steps, gives 3.9745 (se 0.0077).
2. **Their likelihood (eq. 12) is wrong.** It omits the Jacobian from
   prices to innovations, so the −log σ_S and −log σ_L terms and the price
   terms are missing. Without them, inflating the σ's raises the
   likelihood. The determinant term is also wrong: it should be
   −n log Δt − (n/2) log(1 − ρ²).
3. **Their application can't be reproduced.** The fitted model (eq. 13) is
   an ad hoc regression of S on L, not Pilipovic's model. The forward
   price is constrained in an unstated way. Units and contracts are not
   given, and the estimates have implausible standard errors: λ 6.3 (s.e.
   37), σ_S 0.0003, ρ 0.026 (s.e. 0.002).

## Tests (`test_pilipovic`, about 45 s)

| Check | Result |
|---|---|
| F(t, T) is a Q martingale under the exact means | relative error 1e-15; continuous at κ + μ* = 0 (6e-10) |
| Exact first and second moments against Monte Carlo (50,000 paths) | within 1.8 standard errors |
| Black limit (λ = π = 0: S lognormal, F = S) | calls at 80/100/125 within 1 standard error of Black |
| Stationary S with L fixed (λ = 2, σ_S = 0.8: inverse gamma, shape 7.25) | mean 1.000, variance 0.188 against 0.190; P(S > 1.5, 2, 3) 0.105, 0.030, 0.0043 against 0.108, 0.032, 0.0040 (lognormal with the same mean and variance: 0.0023 at 3) |
| Quan–Guan eq. 6 against the exact mean | 30 standard errors low (eq. 7 stepwise within 1) |
| Recovery from ten years of simulated daily prices (5 tenors, 0.3 percent noise) | λ 2.78 ± 0.19 (3), σ_S 0.602 ± 0.009 (0.6), σ_L 0.249 ± 0.004 (0.25), ρ 0.298 ± 0.020 (0.3), π 0.72 ± 0.19 (0.5), μ* 0.0097 ± 0.0001 (0.01), noise 0.0030–0.0031; filtered S within 0.4 percent and λL/(κ + μ*) within 0.2 percent |

The P drift μ of L is not identified in ten years (−0.08 ± 0.08 against
0.02), as with any random-walk drift.

## Natural gas and crude oil

    commodity_pilipovic c:\data\futures_panels\ng_adj5.txt --start 2010-01-01 --end 2024-12-31 --seasonal --no-se
    commodity_pilipovic c:\data\futures_panels\cl_adj5.txt --start 2010-01-01 --end 2024-12-31 --no-se
    commodity_pilipovic c:\data\futures_panels\cl_adj5.txt --start 2010-01-01 --end 2019-12-31 --no-se --paths 0

These are daily panels of the first five contracts. The likelihoods
exclude the first date. Both models have the same number of parameters (12
without the seasonal, 23 with it).

| Panel | Schwartz–Smith | Pilipovic | Difference | Vuong z |
|---|---|---|---|---|
| NG 2010–2024, seasonal | 45,075.96 | 44,796.51 | −279.5 | −2.61 |
| CL 2010–2024 | 71,688.30 | 72,369.73 | +681.4 | +4.33 |
| CL 2010–2019 | 54,519.54 | 54,708.96 | +189.4 | +3.50 |

**Fitted parameters:**
- NG: λ = 2.34 (S − L half-life 3.6 months), σ_S = 0.60, σ_L = 0.40,
  ρ = 0.29.
- CL 2010–2024: λ = 2.18, σ_S = 0.45, σ_L = 0.29, ρ = 0.61.
- For comparison, Schwartz–Smith on CL has κ = 3.04, σ_x = 0.31,
  σ_p = 0.34, ρ = 0.13.
- On NG, Schwartz–Smith degenerates to ρ = −0.87 with σ_x = 1.10 and
  σ_p = 0.77. Its short-term factor becomes a slow spread factor.

**Crude oil fits better with Pilipovic** (z 3.5 without 2020–2024).
Natural gas fits better with Schwartz–Smith.

**The volatility prediction fails in both markets.**
`commodity_pilipovic` splits the days into quintiles of Pilipovic's
filtered ln(S/L) on the previous day. It then sets the realized volatility
of the first contract against each model's volatility.

| Quintile of ln(S/L) | 1 (contango) | 2 | 3 | 4 | 5 (backwardation) |
|---|---|---|---|---|---|
| NG realized | 0.574 | 0.512 | 0.422 | 0.461 | 0.645 |
| NG Pilipovic | 0.485 | 0.504 | 0.512 | 0.517 | 0.529 |
| CL 2010–2019 realized | 0.506 | 0.335 | 0.322 | 0.327 | 0.255 |
| CL 2010–2019 Pilipovic | 0.358 | 0.359 | 0.360 | 0.361 | 0.361 |

(Schwartz–Smith: 0.51 for NG and 0.36 for CL in every quintile.)

- **Natural gas** volatility is U-shaped in S/L.
- **Crude oil** volatility falls as the curve moves from contango into
  backwardation, which is the opposite of the model's direction.
- **The model moves too little.** Its volatility rises with S/L by only
  1–4 points, because it is confined between σ_L and σ_S.
- **So the likelihood gain on crude oil comes from the shape of the curve,
  not from the volatility mechanism.** The level-reverting loadings A and
  B fit the curve differently from the exponential loadings in logs.
- **Use the S/L table for natural gas, not the raw slope table.** The top
  quintile of the raw slope ln(F_first/F_last) is almost all winter days
  (93 percent with November–March front contracts), so the seasonal
  drives it. The filtered S/L is free of the seasonal.

**The smile is mild and upward-sloping.**
- For three-month options on the third contract from the last date's
  factors, the implied volatility rises from strike 0.7F to 1.4F by 0.9
  points (NG, 50.0 to 50.9 percent) and 0.6 points (CL, 40.3 to 40.9).
- At the date with the highest S/L it sits slightly higher and steeper.
- The model cannot produce the put skew of crude oil options.

## Usage

    commodity_pilipovic panel.txt [--start YYYY-MM-DD] [--end YYYY-MM-DD]
        [--seasonal] [--no-se] [--paths N]

The panel format is that of `tools/futures_panel.py` (as for
`commodity_ss_jump`). `--paths` sets the Monte Carlo pairs for the smiles
(default 20,000; 0 for none).
