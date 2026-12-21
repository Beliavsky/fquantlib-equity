# Displaced VIX driven by a NIG Lévy process

`qf_vix_nig` extends the [displaced lognormal model](VIX_DISPLACED.md) with
fat-tailed shocks:

    VIX_t = c + exp(x_t),   dx = κ(μ − x) dt + dL,

L is a normal inverse Gaussian (NIG) Lévy process with mean 0, variance σ²
a year, and shape parameters (α, β), where |β| < α. Its cumulant is

    ψ(u) = m u + δ[γ − √(α² − (β + u)²)],

with γ = √(α² − β²), δ = σ²γ³/α² and m = −δβ/γ. Parameters:
`nig_vix(c, kappa, mu, sigma, alpha, beta)`.

## Why NIG and not Student-t

A Student-t shock has no moment-generating function. With t shocks in
log VIX, E[VIX_T], and so the future, is infinite at every horizon unless
VIX is capped. NIG tails are semi-heavy, decaying like e^(−(α − β)x) in
the upper tail, so E[(VIX − c)^p] is finite for p < α − β. No cap is needed
as long as α − β > 1, and E[VIX²] needs α − β > 2. On daily log VIX
changes, NIG also fits better than the t, by 37 log-likelihood points.

- α → ∞ with β = 0 is the Gaussian displaced model.
- β > 0 makes the upper tail heavier.
- α and β are the same at every time scale, while δ grows with time. So a
  Lévy driver has heavier tails over a day than over a month.

## Functions

| function | what |
|---|---|
| `nig_future(p, vix0, tau)` | F = c + exp(m_τ + K(1)), with m_τ = μ + (ln(VIX₀ − c) − μ)e^(−κτ). NaN unless α − β > 1 |
| `nig_put`, `nig_call` | undiscounted: the put by COS on Y = x_τ − m_τ (1024 terms), the call by parity |
| `nig_cumulant(p, tau, u)` | K(u) = ∫₀^τ ψ(u e^(−κs)) ds (composite Gauss–Legendre), complex u |
| `nig_psi`, `nig_log_density` | the driver's cumulant; the NIG log density |
| `nig_fit(vix, dt [, c_min])` | floor c with a 95% likelihood-ratio interval, κ, μ, σ, α, β, and the gain over the Gaussian fit |
| `nig_innovation_loglik` | maximum-likelihood NIG fit to a sample (Nelder–Mead) |

### Estimation

For each c on a grid with steps of 0.1, searched coarse to fine:

1. Fit an AR(1) to x = ln(VIX − c) by least squares.
2. Fit the innovations as NIG by maximum likelihood.
3. The profile log likelihood of the VIX series is the NIG log likelihood
   minus Σ ln(VIX_i − c).

The exact innovation of a Lévy OU over one step is not exactly NIG. It
has the same α and β, and δ scaled by h = (1 − b²)/(2κ), which is exact as
κΔt → 0. This makes the method a two-step quasi-likelihood.

## Results on VIX history, 1990–2026

`fpm run --profile release vix_elasticity -- spy_gspc_vix_indices.csv` prints
the `nig` rows. The whole run takes about 30 seconds.

| sampling | period | c (95%) | κ | c + e^μ | σ | α | β | α − β | α δ per step | gain over Gaussian |
|---|---|---|---|---|---|---|---|---|---|---|
| daily | 1990–2026 | 5.6 (5.1–5.9) | 5.3 | 17.8 | 1.57 | 11.0 | 2.4 | 8.5 | 1.07 | 671 |
| daily | 1990–2007 | 4.6 (3.9–5.3) | 4.2 | 17.8 | 1.23 | 16.5 | 2.6 | 13.8 | 1.55 | 215 |
| daily | 2008–2019 | 5.5 (4.7–6.1) | 5.4 | 17.2 | 1.76 | 9.7 | 2.4 | 7.2 | 1.02 | 217 |
| daily | 2020– | 8.9 (8.0–9.5) | 9.4 | 19.3 | 2.31 | 7.9 | 2.5 | 5.4 | 1.10 | 128 |
| weekly | 1990–2026 | 5.4 (4.2–6.3) | 4.1 | 17.8 | 1.36 | 6.3 | 1.0 | 5.3 | 1.25 | 96 |
| weekly | 1990–2007 | 4.6 (2.7–6.0) | 2.9 | 17.6 | 1.04 | 10.1 | 0.9 | 9.2 | 2.00 | 22 |
| weekly | 2008–2019 | 4.8 (2.3–6.5) | 4.2 | 17.3 | 1.47 | 6.3 | 1.3 | 5.0 | 1.40 | 30 |
| weekly | 2020– | 8.3 (5.1–9.9) | 8.5 | 19.2 | 2.03 | 4.9 | 1.2 | 3.7 | 1.45 | 17 |

- **Fat tails are decisive.** NIG beats the Gaussian by 671 log-likelihood
  points on daily data and 96 on weekly. The upper tail is the heavier one
  (β > 0).
- **No cap is needed.** α − β is 3.7–13.8, so the future and E[VIX²] are
  finite in every fit. The tightest case is weekly since 2020, where
  moments are finite up to the 3.7th power.
- **The floor is a little lower than in the Gaussian model:** 5.4–5.6
  rather than 6.2 over the whole sample. Part of what the Gaussian
  attributed to the floor was the fat upper tail. Since 2020 the floor is
  8.3–8.9.
- **Tails do not thin with horizon as a Lévy process would.** If L were
  Lévy, α δ for a weekly step would be about 5 times its daily value. It is
  1.25 against 1.07, and α is 6.3 weekly against 11.0 daily. Weekly changes
  are much fatter-tailed than a sum of independent daily NIG shocks. This
  is the volatility clustering found in the futures (a pooled GARCH half-life
  of 1–2 weeks, [VX_GARCH.md](VX_GARCH.md)), seen through the tails. For pricing, take α and β from the
  horizon of the options, or from option prices, not from daily data.

### Smile implications

One month, VIX₀ = 15, with the weekly whole-sample fits:

| strike | 12 | 15 | 20 | 25 | 30 | 40 |
|---|---|---|---|---|---|---|
| Gaussian displaced (c 6.16, σ 1.47): call | 4.435 | 2.150 | 0.471 | 0.091 | 0.017 | 0.001 |
| Black vol | 0.69 | 0.76 | 0.82 | 0.86 | 0.89 | 0.93 |
| NIG displaced (c 5.4, σ 1.36, α 6.28, β 0.98): call | 4.430 | 2.130 | 0.515 | 0.141 | 0.047 | 0.009 |
| Black vol | 0.69 | 0.74 | 0.85 | 0.94 | 1.02 | 1.14 |

Both models give a future of 16.36. NIG makes the upper wing much steeper:
the call at 40 is worth nine times the Gaussian price. This fills the main
gap the Gaussian displaced model left, its flat upper wing. These are
historical parameters, so the risk-neutral smile, with the volatility risk
premium, sits higher.

## Skew that depends on the level

`qf_vix_nig_level` lets the skew of the shocks depend on the level of VIX.
The idea is that a large fall from VIX 15 is implausible, while a fall
from 40 is not. The model is in discrete time, at the step it was fitted
on (a day or a week):

    x' = μ + b(x − μ) + e,   e ~ NIG(α, β(VIX), δh, −δhβ/γ),
    β(VIX) = α tanh(r0 + r1 ln(L/20)),   L = VIX clamped to [5, 100].

- **Clamp.** Clamping L keeps β/α below 1. The upper tail then decays at
  α − β(L) or faster, and the future exists when that is above 1
  (`nig_level_max_moment`).
- **r1 = 0** is the constant-skew model in discrete form.
- **Pricing.** The model is not affine, so `nig_level_strip` propagates
  the distribution of x on a grid of 1600 cells. Each step's transition is
  the NIG mass of each cell, by 3-point Gauss–Legendre. The function
  returns the future, calls and puts.
- **Estimation.** `nig_level_fit` takes the floor from the constant-skew
  fit, then fits the AR(1) by least squares. The NIG innovations are
  fitted by maximum likelihood twice, with r1 free and with r1 = 0, for the
  likelihood-ratio test.

### Evidence

First, residual skewness of the AR(1) in log(VIX − 5.6), daily, by VIX
level at the start:

| VIX | < 13 | 13–16 | 16–20 | 20–25 | 25–30 | 30–40 | ≥ 40 |
|---|---|---|---|---|---|---|---|
| skewness | +1.44 | +1.03 | +1.04 | +0.48 | +0.61 | +0.63 | −0.04 |

Second, fits with level-dependent skew (`nig_level` rows of
`vix_elasticity`). The likelihood-ratio statistic is against a constant
skew, χ²(1), with 3.84 at 5%. Skewness is that of one step's shock:

| sampling | period | r1 | skew at VIX 12 | at 20 | at 40 | LR |
|---|---|---|---|---|---|---|
| daily | 1990–2026 | −0.19 | 0.87 | 0.59 | 0.20 | 14.0 |
| daily | 1990–2007 | −0.34 | 0.68 | 0.27 | −0.28 | 15.2 |
| daily | 2008–2019 | −0.16 | 0.94 | 0.71 | 0.39 | 4.6 |
| daily | 2020– | −0.24 | 1.27 | 0.93 | 0.45 | 4.6 |
| weekly | 1990–2026 | −0.37 | 0.80 | 0.32 | −0.35 | 9.6 |
| weekly | 1990–2007 | −0.19 | 0.35 | 0.15 | −0.13 | 0.9 |
| weekly | 2008–2019 | −0.42 | 0.87 | 0.35 | −0.38 | 5.4 |
| weekly | 2020– | −0.63 | 1.40 | 0.63 | −0.45 | 4.5 |

- **Skew falls with the level in all eight fits.**
  - The effect is significant on the whole sample, both daily (p ≈ 0.0002)
    and weekly (p ≈ 0.002).
  - In every subperiod except weekly 1990–2007, which is short and quiet,
    it is significant at 5%.
- **At VIX 12** the one-step shock has skewness 0.8–1.4. **At VIX 40**
  it is close to symmetric, or slightly negative on weekly data, where
  large falls from a spike are common.
- **Scale does not vary with the level** once the floor is in (LR 0.1
  daily, 0.3 weekly), so only the shape needs to move.
- **For options:** at low VIX the model steepens the upper wing beyond a
  constant skew. After a spike it flattens the smile, since the skew is
  smaller then.

### Is it in S&P 500 and VIX futures returns?

`tools/level_skew.py` repeats the test on two series:

- **S&P 500 (^GSPC, 1990–2026) and SPY (1993–2026):** log returns divided
  by the VIX-implied volatility over the interval.
- **Monthly VIX futures (2013–2025):** daily changes of log(F − 6.2)
  divided by the volatility of their maturity bucket.

The scale of both standardized series moves with the level: for the S&P,
returns are smaller than VIX implies by a different amount at each level.
So the NIG fits let the scale and the skew depend on the level, and test
them in turn.

| series | LR: scale varies | LR: skew varies, given scale | skew at VIX 12 / 20 / 40 |
|---|---|---|---|
| S&P 500, daily | 176 | 0.6 | −0.42 / −0.41 / −0.38 |
| S&P 500, weekly | 8.1 | 0.0 | −0.84 / −0.80 / −0.75 |
| SPY, daily | 182 | 0.5 | −0.50 / −0.47 / −0.42 |
| VIX futures, front (5–35 days) | 155 | 1.2 | +1.17 / +1.05 / +0.88 |
| VIX futures, middle (36–119 days) | 532 | 21 | +0.77 / +0.95 / +0.99 |
| VIX futures, back (120–250 days) | 1006 | 40 | +0.31 / +0.57 / +0.66 |
| VIX futures, daily mean across contracts | 238 | 7.5 | +0.61 / +0.77 / +0.79 |

- **S&P 500: no level-dependent skew.** The skew is the same at every
  level: about −0.4 daily and −0.8 weekly. Moment skewness by bucket looks
  less negative at high VIX (−0.67 below 13, −0.28 above 40), but the
  standard errors are large. A fit with only the skew free reports a
  significant effect, of the wrong sign, which is the scale variation
  leaking into β.
- **VIX futures: not the spot pattern.** Front contracts have a positive
  skew of about +1 at every level. Longer contracts, and the daily mean
  across contracts, are slightly more skewed at high VIX, the opposite of
  spot VIX. That effect is modest: the likelihood ratios of 21 and 40 count
  each contract-day as independent, and same-day contracts are highly
  correlated. The scale effect is far stronger, so a floor of 6.2 does not
  flatten the futures' volatility across levels. A floor near 9 does
  better on 2013–2025.
- **So the level-dependent skew is a feature of spot VIX.** The overall
  signs mirror each other: VIX is skewed up and the S&P down, through their
  negative correlation. But the S&P's skew does not move with the level,
  so spot VIX's falling skew is not an image of equity returns. It most
  likely comes from spot VIX's own dynamics near its floor (a fast,
  short-lived component). That component is averaged out in the futures,
  which are expectations of VIX over a month or more.
- **For pricing VIX options and futures**, which settle on VIX but are
  priced off the futures curve, use a constant skew (`qf_vix_nig`) with a
  level-dependent scale or floor. The level-dependent skew of
  `qf_vix_nig_level` belongs to models of spot VIX itself, such as
  short-dated VIX options near settlement or risk on spot VIX.

### Verification of the level model

`test/test_vix_nig_level.f90`:

- **Closed form.** With r1 = 0, the grid future matches the closed form of
  the discrete NIG AR(1) to 7e-5 relative, and put–call parity holds.
- **Monte Carlo.** With r1 = −0.8, the grid future and the calls at 16
  and 22 are within 0.4 standard errors of a 200,000-path simulation of the
  same chain.
- **Skewness** falls from 1.59 at VIX 12 to −1.40 at VIX 50.
- **Estimation.**
  - On 30,000 simulated daily steps with r1 = −0.8, the estimate is
    −0.77, and the likelihood ratio rejects a constant skew (3118).
  - With r1 = 0, the estimate is −0.015 and the statistic is 0.7.

## Verification

`test/test_vix_nig.f90` runs in about 30 seconds:

- **Gaussian limit.** With α = 3000 and β = 0, the future, calls and puts
  match `qf_vix_displaced` to 1e-7 VIX points.
- **Cumulant.** K″(0) equals the OU variance σ²(1 − e^(−2κτ))/(2κ) to 1e-8
  relative. The NIG density integrates to 1 to 1e-8.
- **Monte Carlo.** An independent simulation of x uses NIG increments drawn
  as inverse Gaussian mixtures (100,000 paths, 250 steps, c = 6, α = 5,
  β = 2). The future and the calls at 16 and 22 match within 1 standard
  error: 17.171 against 17.173 ± 0.019.
- **Moment guard.** The future is NaN when α − β ≤ 1.
- **Estimation.** On 20,000 simulated weekly steps with c = 6, α = 4 and
  β = 1.5, the fit gives:
  - c = 6.00, with interval 5.6–6.3;
  - κ, σ, α and β of 2.86, 1.21, 3.92 and 1.49, against true values of
    3, 1.2, 4 and 1.5.
