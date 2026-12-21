# Pooled GARCH for VIX futures

`qf_vx_garch` fits one GARCH model to the daily returns of all monthly VIX
futures, with a parametric Samuelson effect and, optionally, a level effect.
`vx_garch_fit` runs it on the 2013–2025 panel of
[VIX_FUTURES_HISTORY.md](VIX_FUTURES_HISTORY.md).

## Why pool

A contract trades for about 345 calendar days, and only part of that
history is liquid. A GARCH fitted to each contract separately would rest on a
few hundred noisy returns.

Splicing contracts into a continuous series has its own problems: a jump in
time to expiry at every roll, and so a jump in volatility (the Samuelson
effect). Instead, every contract shares one set of parameters, and its
maturity enters the model through a volatility factor.

## The model

For contract i on trading day t, with τ calendar days to expiry and price F
at the start of the return:

    r_{i,t} = μ + g(τ) (F/20)^γ √h_{i,t} z_{i,t}
    u_{i,t} = (r_{i,t} − μ) / (g(τ) (F/20)^γ)
    h_{i,t+1} = ω + (a_neg 1[u < 0] + a_pos 1[u ≥ 0]) u_{i,t}² + β h_{i,t}      (GJR)
    h_{i,t+1} = ω + α h_{i,t} (z_{i,t} − θ)² + β h_{i,t},  z = u/√h            (NAGARCH)

- **Shocks z.** Normal, or Student t scaled to unit variance.
- **GJR or NAGARCH.**
  - GJR's news impact has a kink at 0, with separate slopes for falls and
    rises.
  - NAGARCH's news impact is a parabola with its minimum at z = θ.
    θ < 0 makes rises raise the variance more than falls.
  - NAGARCH persistence is β + α(1 + θ²), exact for any shock of mean 0.
- **Maturity factor.** g(τ)² = s(τ)/s(30), with
  s(τ) = e^{−2k₁t} + b² e^{−2k₂t} + 2ρb e^{−(k₁+k₂)t} and t = τ/365.
  - This is the variance of d ln F(t, T) when ln VIX is driven by two
    correlated Ornstein–Uhlenbeck factors (Bergomi's two-factor model), as in
    the bucket fits of VIX_FUTURES_HISTORY.md.
  - Free fits put ρ on its bound of 1, so ρ is held at 1. g is then a sum of
    two exponentials.
- **h is in reference units:** the daily variance of a contract 30 days from
  expiry priced at 20.
- **External shock (GARCH-X).** An optional shock s_t, such as the S&P 500
  return over its implied volatility, adds
  (δ₋ 1[s < 0] + δ₊ 1[s ≥ 0]) s² h to either recursion.
- **Covariates.** Up to four more covariates x_k scale the volatility by
  exp(Σ γ_k x_k), as used in [VXX_VOL.md](VXX_VOL.md).
- **Level factor.** γ > 0 makes returns more volatile at higher prices.
  γ = 0 gives the plain GARCH; holding h constant gives a model in which
  volatility depends only on τ and F.
- **Each contract has its own state.**
  - A new contract's state starts from the state of the next shorter contract
    on the same day. The front contract starts from the unconditional
    variance.
  - Contracts list about 345 days before expiry, and only returns 5–250 days
    from expiry enter the likelihood. The earlier returns serve as a burn-in.
  - The last 5 days before expiry are dropped (settlement effects), and so
    are the thin back months.
- **Returns stay within one contract.** Each is a daily log change between
  consecutive trading dates of the panel. The `c=` option models
  ln(F − c) instead.

**Estimation.**
- **Composite quasi-likelihood.** Same-day returns of different contracts are
  strongly correlated, so the likelihood, which treats them as independent,
  is a composite (independence) quasi-likelihood. Its estimates are
  consistent, but its likelihood ratios are not χ², and inverse-Hessian
  standard errors are too small.
- **Clustered standard errors.** `vx_garch_fit` therefore also reports
  sandwich standard errors clustered by date,
  H⁻¹ (Σ_d s_d s_dᵀ) H⁻¹, with s_d the score of day d's returns.
  - For μ, ω, a and β these are 2–3 times the naive ones.
  - For the maturity factor they are smaller, since g is identified across
    the contracts of one day, where the common shock cancels.
- **Optimizer.** BFGS on transformed parameters (logs, and atanh for ρ),
  with three starting points for the maturity factor.

## Verification (`test/test_vx_garch.f90`)

| Check | Result |
|---|---|
| g(30) = 1; ρ = 1 gives a normalized sum of exponentials; b = 0 gives one factor | 1e−16 |
| Filter against the recursion written out by hand on a 3-contract panel given out of order (sorting, state inheritance, burn-in), GJR and NAGARCH | 8e−16 |
| Normal and standardized t log densities | exact |
| Recovery from a simulated panel: 2400 days, 19,314 returns, same-day shocks multivariate t with correlation 0.7, γ = 0.5 | all 10 parameters within 2.1 clustered SEs (GJR), 2.0 (NAGARCH; θ −1.03 against −1) |
| The clustered SEs of μ, ω, a, β and ν exceed the naive ones | ratio ≥ 1.55 |

## Results, 2013–2025

There are 24,956 returns in the likelihood, from 151 contracts on 3155
dates. Log likelihoods by model:

| Model | Parameters | Log likelihood |
|---|---|---|
| Constant variance, t | 6 | 59,217.8 |
| Level only, t | 7 | 59,823.7 |
| GARCH, normal | 8 | 59,894.1 |
| GARCH, t | 9 | 61,146.4 |
| GARCH and level, t | 10 | 61,230.6 |
| NAGARCH, t | 9 | 61,203.2 |
| NAGARCH and level, t | 10 | 61,281.6 |

Estimates, with date-clustered standard errors:

| | GARCH, t | GARCH and level, t | Level only, t |
|---|---|---|---|
| μ (daily) | −0.00147 (0.00027) | −0.00144 (0.00027) | −0.00177 (0.00029) |
| a_neg | 0.038 (0.026) | 0.046 (0.028) | |
| a_pos | 0.291 (0.039) | 0.263 (0.035) | |
| β | 0.750 (0.032) | 0.732 (0.034) | |
| ν | 5.46 (0.50) | 5.51 (0.51) | 3.63 (0.23) |
| k₁, k₂ (a year) | 0.90, 9.7 | 0.94, 9.7 | 0.86, 9.4 |
| b | 1.30 | 1.56 | 1.75 |
| γ | | 0.62 (0.10) | 1.00 (0.07) |
| Persistence (symmetric z) | 0.915 | 0.887 | |
| Persistence (empirical E[z²; z ≷ 0]) | 0.956 | 0.922 | |
| Half-life, days (empirical) | 15.4 | 8.6 | |
| Vol at 30 days, F = 20 (annual) | 0.64 | 0.67 | 0.76 |
| Lag-1 autocorrelation of z² | 0.022 | 0.027 | 0.114 (constant variance: 0.216) |

**Maturity-adjusted volatility by price** (sample against model, annualized
at 30 days):

| F | < 13 | 13–15 | 15–17 | 17–20 | 20–23 | 23–27 | 27–32 | 32–40 | > 40 |
|---|---|---|---|---|---|---|---|---|---|
| Returns | 427 | 1715 | 4661 | 9425 | 2854 | 3012 | 2511 | 300 | 51 |
| Sample | 0.40 | 0.56 | 0.64 | 0.69 | 0.93 | 0.82 | 0.96 | 1.41 | 2.35 |
| Level only | 0.46 | 0.54 | 0.61 | 0.69 | 0.80 | 0.94 | 1.09 | 1.28 | 1.83 |
| GARCH and level | 0.40 | 0.48 | 0.54 | 0.72 | 0.95 | 0.88 | 1.04 | 1.84 | 2.91 |

NAGARCH estimates, with date-clustered standard errors:

| | NAGARCH, t | NAGARCH and level, t |
|---|---|---|
| α | 0.153 (0.028) | 0.145 (0.027) |
| θ | −0.73 (0.15) | −0.69 (0.15) |
| β | 0.702 (0.026) | 0.697 (0.027) |
| ν | 5.60 (0.53) | 5.63 (0.54) |
| γ | | 0.59 (0.10) |
| Persistence | 0.937 | 0.911 |
| Half-life, days | 10.7 | 7.4 |
| Lag-1 autocorrelation of z² | 0.033 | 0.037 |

## Findings

- **NAGARCH beats GJR, as it did for SPY.** With the same number of
  parameters, it raises the composite log likelihood by 57 (51 with the level
  factor). θ = −0.7 (0.15) puts the minimum of the news impact at a fall of
  0.7 standard deviations, so rises raise volatility more than falls. A
  shock of +2 raises next-day variance about 4.3 times as much as a shock
  of −2 ((2.7/1.3)²). That is the same inverse leverage as GJR's, but with
  a smooth curve rather than a kink. The other conclusions (γ ≈ 0.6, a
  half-life of 1–2 weeks) hold under either form.
- **Volatility clusters strongly.** GARCH raises the composite log likelihood
  by 1929 over constant variance. It removes the autocorrelation of squared
  shocks: lag 1 falls from 0.22 to 0.02.
- **The shocks are fat-tailed** (ν ≈ 5.5).
- **Vol has a short memory.** The half-life of a volatility shock is
  1–2 weeks: 8.6 days with the level effect, 15 without. The earlier
  "about 5 days" in VIX_NIG.md was a rough figure.
- **Up moves raise volatility, down moves hardly do.** a_pos ≈ 0.26–0.29 is
  six times a_neg ≈ 0.04, and a_neg is not distinguishable from 0. This is
  an inverse leverage effect, the mirror image of the S&P 500's.
- **Volatility rises with the price, as you expected.**
  - Maturity-adjusted vol goes from 0.40 below F = 13 to 0.69 at 17–20,
    0.96 at 27–32 and 2.3 above 40.
  - A model in which vol depends only on τ and F gives γ = 1.00 (0.07). The
    volatility of log returns is then about proportional to F.
- **But the level alone explains much less than GARCH.**
  - Its likelihood gain over constant variance is 606, against 1929 for
    GARCH.
  - It leaves squared shocks autocorrelated (0.11 at lag 1) and the shocks
    very fat-tailed (ν = 3.6, excess kurtosis 34).
  - The reason: after a spike, volatility decays within weeks, while the
    VIX level decays over months. So a deterministic local-vol function of
    (τ, F) cannot match both the spike and its aftermath.
- **Both effects are needed.** With GARCH, γ falls to 0.62 (0.10). That is
  still about 6 clustered standard errors from 0, and the composite
  likelihood gains 84. The level also takes over part of the persistence:
  the half-life falls from 15 to 8.6 days.
- **The power law is too steep at the top.** The combined model overpredicts
  vol above F = 32 (1.84 against 1.41, and 2.9 against 2.35) and
  underpredicts at 13–17. The level effect may saturate. A displaced or
  bounded form, such as (F − c)/F, is worth trying.
- **The shocks remain right-skewed** (skewness 1.2 under every GARCH fit).
  A skewed Student t (Hansen) is the next step for the shock distribution.
- **The contracts' states move together.**
  - On a typical day, log h differs across contracts by 0.09 (median
    standard deviation; 90th percentile 0.24).
  - log h of the 1st and 4th contracts correlates 0.91 over days.
  - So a single common state with the maturity factor (the "common-state"
    model) is a close approximation. The DCC model of the first six tenors
    can take its marginals from this fit.
- **The drift is the roll-down.** μ ≈ −0.15% a day is the contango roll-down
  plus the convexity term −σ²/2.

## Usage

```
vx_garch_fit vx_panel.csv [c=0] [lo=5] [hi=250] [states=file.csv]
```

`states=` writes, for every return of the GARCH-and-level fit, the date,
contract, τ, return, whether it is used, h, g (including the level factor)
and z.

## Files

| File | What it is |
|---|---|
| `src/qf_vx_garch.f90` | the model, the filter, the fit and the standard errors |
| `app/vx_garch_fit.f90` | the CLI: five fits, by maturity and price bucket, shock diagnostics |
| `test/test_vx_garch.f90` | the checks above |
| `app/vxx_vol_fit.f90` | the same model on VXX with covariates ([VXX_VOL.md](VXX_VOL.md)) |
