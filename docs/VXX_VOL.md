# What predicts VXX volatility?

`vxx_vol_fit` tests which quantities, known at the close, predict the next
day's volatility of VXX:

- **VVIX** (the implied volatility of VIX options);
- **VIX**;
- **F30**, the 30-day constant-maturity VIX future;
- **term-structure inversion**, measured on the VIX indices and on the
  futures.

It applies `qf_vx_garch` (see [VX_GARCH.md](VX_GARCH.md)) to a single series.
VXX holds a roughly 30-day constant-maturity futures position, so there is
no Samuelson effect to adjust for: τ is held at 30 days and g = 1.

```
vxx_vol_fit spy_vxx_vix.csv [panel=vx_panel.csv]
```

## Data

- **`spy_vxx_vix.csv`.** Yahoo closes of VXX, split-adjusted, from its launch
  in 2018, with VIX, VIX3M and VVIX. Missing index values (8 days of VVIX)
  are carried forward.
- **VXX returns** start at the first price change: the first two days have
  the same stale price. That gives 2236 daily returns, from 2018-01-26 to
  2026-12-17.
- **From `vx_panel.csv`** (1857 of those days, to 2025-06-16):
  - F30, interpolated in time to expiry between the monthly contracts around
    30 days;
  - the front spread log(F1/F2).

## Model

r_t = μ + √h_t · exp(Σ_k γ_k x_{k,t−1}) · z_t, with z Student t.

h_t is either constant or a NAGARCH state. Every covariate is taken at the
close before the return:

| Name | x | Coefficient γ means |
|---|---|---|
| VVIX | log(VVIX/100) | volatility ∝ VVIX^γ |
| VIX | log(VIX/20) | volatility ∝ VIX^γ |
| inv | log(VIX/VIX3M), > 0 when the index curve is inverted | volatility × e^{γ·inv} |
| F30 | log(F30/20) | volatility ∝ F30^γ |
| finv | log(F1/F2), > 0 when the futures curve is inverted | volatility × e^{γ·finv} |

**Standard errors.** Each day is its own cluster, so the sandwich standard
errors are the Bollerslev–Wooldridge robust ones.

**Model comparisons.**
- Non-nested pairs (VVIX against VIX, VIX against F30) are compared by a
  Vuong test: the mean daily log-likelihood difference over its standard
  error.
- A model-free check regresses the log of VXX's realized volatility over the
  next 21 days on the log of the predictor. Its standard error comes from
  non-overlapping windows.
- The fullest model is refitted with each stress episode left out of the
  likelihood. The state still runs through the episode.

## Results

### Covariates

The covariates are highly correlated. VIX and F30 correlate 0.96; inv and
finv correlate 0.88. Inversion is relatively rare: the index curve is
inverted on 194 days and the futures curve on 339.

### Fits, 2018–2026 (2236 returns)

| Model | Log likelihood | Key estimates (robust SE) |
|---|---|---|
| Constant | 4031.9 | |
| Constant + VVIX | 4191.0 | γ_VVIX 2.29 (0.12) |
| Constant × VVIX (power 1) | 4137.3 | c = 0.671 (0.024) |
| NAGARCH | 4238.9 | |
| NAGARCH + VVIX | 4253.1 | γ_VVIX 1.28 (0.22) |
| NAGARCH + VIX | 4243.5 | |
| NAGARCH + VVIX + VIX | 4253.9 | γ_VVIX 1.14 (0.24), γ_VIX 0.15 (0.11) |
| NAGARCH + VIX + inv | 4246.3 | |
| NAGARCH + VVIX + VIX + inv | 4268.8 | γ_VVIX 1.73 (0.22), γ_VIX −0.33 (0.13), γ_inv 2.77 (0.45); half-life 4.5 days |

- The Vuong statistic of VVIX against VIX (NAGARCH) is 1.91, favoring VVIX.

### Futures overlap, 2018–2025-06 (1857 returns)

| Model | Log likelihood | Key estimates (robust SE) |
|---|---|---|
| NAGARCH + VIX | 3473.8 | |
| NAGARCH + F30 | 3472.2 | |
| NAGARCH + VIX + F30 | 3476.3 | γ_VIX 1.39 (0.47), γ_F30 −1.17 (0.51) |
| NAGARCH + F30 + finv | 3473.0 | γ_finv 0.92 (0.79) |
| NAGARCH + VVIX + F30 + finv | 3489.8 | γ_VVIX 1.49 (0.22), γ_F30 −0.19 (0.13), γ_finv 2.01 (0.53) |
| NAGARCH + VVIX + VIX + inv + finv | 3495.6 | γ_inv 2.53 (0.67), γ_finv −0.05 (0.77) |

- The Vuong statistic of VIX against F30 is 1.61.

### Forward 21-day realized volatility of VXX

| Predictor | Mean RV / predictor | Median | Slope of log RV on log predictor (SE) | R² |
|---|---|---|---|---|
| VVIX/100 | 0.63 | 0.56 | 1.12 (0.24) | 0.17 |
| VIX/100 | 3.45 | 2.99 | 0.33 (0.13) | 0.06 |

### Leaving out each episode (NAGARCH + VVIX + VIX + inv)

| Left out | γ_VVIX | γ_VIX | γ_inv |
|---|---|---|---|
| none | 1.73 (0.22) | −0.33 (0.13) | 2.77 (0.45) |
| Feb–Mar 2018 | 1.73 | −0.31 | 2.80 |
| Feb 20 – Apr 2020 | 1.74 | −0.34 | 2.74 |
| 2022 | 1.41 | −0.13 | 2.58 |
| Aug 2024 | 1.72 | −0.32 | 2.79 |
| Apr 2025 | 1.70 | −0.31 | 2.72 |

## Findings

- **VVIX predicts VXX volatility, with a scale factor of about 0.6–0.7.**
  - The likelihood fit of volatility = c·VVIX gives c = 0.67 (0.02).
  - The realized forward 21-day volatility averages 0.63 × VVIX (median
    0.56).
  - Its log-log slope of 1.12 (0.24) is consistent with proportionality.
- **The factor is below 1 for two reasons, both expected:**
  - VVIX is priced off VIX futures that expire within 30 days, which are more
    volatile than VXX's constant 30-day position (the Samuelson effect);
  - VVIX carries a volatility risk premium.
- **VVIX is a much better predictor than VIX.**
  - For realized volatility, R² is 0.17 against 0.06.
  - In the likelihood, the Vuong statistic is 1.9 (a two-sided p of about
    0.06).
  - With both in the model, VIX adds nothing.
- **VVIX adds to GARCH, but does not replace it.**
  - NAGARCH alone (4238.9) beats VVIX alone (4191.0).
  - Adding VVIX to NAGARCH gains 14 log-likelihood points, with
    γ_VVIX = 1.28 (0.22).
  - GARCH captures short bursts, VVIX the slower level of uncertainty.
- **VIX against F30: no clear winner.**
  - They correlate 0.96, and the Vuong statistic of 1.6 slightly favors VIX.
  - In a joint fit their coefficients take opposite signs (+1.39, −1.17).
    That is the signature of collinearity, or of the spot-futures basis
    mattering.
- **Holding VVIX, the level and the GARCH state fixed, VXX is more volatile
  when the term structure is inverted.**
  - γ_inv = 2.77 (0.45), about 6 robust standard errors.
  - Going from typical contango (inv ≈ −0.12) to a moderately inverted curve
    (inv ≈ +0.10) multiplies volatility by about e^{2.77×0.22} ≈ 1.8.
  - With the inversion in the model, the VIX coefficient turns negative
    (−0.33). At a given curve shape, a higher VIX does not add volatility, so
    the level effect works mainly through the shape of the curve.
  - The result survives leaving out each stress episode: γ_inv stays between
    2.58 and 2.80.
- **The index measure of inversion beats the futures one.**
  - The futures inversion log(F1/F2) matters only when VVIX is in the model
    (2.01, SE 0.53).
  - Given the index measure log(VIX/VIX3M), it adds nothing (−0.05, SE 0.77).
  - Spot VIX against VIX3M seems to capture the relevant stress better than
    the futures spread.
- **The covariates take over GARCH's slow component.** With VVIX and
  inversion in the model, the GARCH half-life falls from about 7 days to 4.5.

## Does S&P 500 news add to VXX's own news?

SPY and VXX daily returns correlate −0.76. To test whether SPY's shock
carries information about VXX's next-day variance beyond VXX's own shock,
the NAGARCH recursion gets a GARCH-X term:

    h_{t+1} = ω + α h_t (z_t − θ)² + β h_t + (δ₋ 1[s_t < 0] + δ₊ 1[s_t ≥ 0]) s_t² h_t

- s_t is the SPY return divided by the daily volatility implied by the
  previous VIX close.
- The δ's are unconstrained. h is floored at 10⁻¹².

| Model | Log likelihood | δ₋ (robust SE) | δ₊ (robust SE) |
|---|---|---|---|
| NAGARCH (own news) | 4238.9 | | |
| NAGARCH + SPY news | 4243.6 | −0.022 (0.038) | −0.054 (0.013) |
| SPY news only (α = 0) | 4144.5 | 0.178 (0.027) | −0.086 (0.004) |
| NAGARCH + VVIX + VIX + inv | 4268.8 | | |
| … + SPY news | 4273.3 | −0.083 (0.037) | −0.062 (0.029) |

- **VXX's own news matters far more than SPY's.**
  - Each model has 6 free parameters, yet the one using VXX's own shock beats
    the one using SPY's shock by 94 log-likelihood points (likelihood ratio
    189).
  - Used alone, SPY news behaves like a leverage effect. Falls raise VXX
    variance (δ₋ = 0.18) and rallies lower it (δ₊ = −0.09).
- **Given VXX's own shock, SPY adds a little, and with a negative sign.**
  - The likelihood ratio is 9.6 on 2 degrees of freedom (p ≈ 0.008), or 9.0
    with the covariates.
  - Both δ's are negative: δ₊ = −0.054 (4 SEs) in the plain model, and both
    about −0.06 to −0.08 (2–2.3 SEs) with the covariates.
  - So for a given VXX move, a larger simultaneous SPY move predicts lower
    VXX variance the next day.
- **Reading.** A VXX move that comes with a matching equity move is
  "explained" news. A VXX move without one — volatility repricing on its
  own — is followed by higher volatility.
  - The effect is clearest after rallies. On a day when SPY rises 2σ and VXX
    falls 1.5σ, the own-news term adds 0.161 × (−1.5 + 1.02)² ≈ 0.04 to
    h_{t+1}/h_t.
  - The SPY term subtracts 0.054 × 4 ≈ 0.22, so variance falls faster than
    VXX's own move implies.
  - After selloffs the SPY term is small next to the own-news term: −0.09
    against +1.0 for a 2σ SPY fall with a 1.5σ VXX rise.
- **Persistence.** The derived persistence assumes E s² = 1. The sample mean
  is 0.65, because VIX overstates realized S&P volatility. So the half-lives
  reported for the SPY models are only rough.

### Caveats

- All fits are in-sample.
- Inversions come in a few episodes. The leave-one-out check covers the
  largest of them, but the effective sample remains small.
- The futures overlap ends in June 2025.
