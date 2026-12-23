# Dynamic Nelson–Siegel model and forecasts of commodity futures curves

[Back to features](FEATURES.md)

`qf_commodity_dns` and `commodity_dns_fit` fit the dynamic Nelson–Siegel
model to a futures panel by Kalman filter. The model comes from Diebold and
Li (2006) for yields, and Grønborg and Lunde (2016) applied it to oil
futures. The filter is `qf_kalman`, and the panels come from
`tools/futures_panel.py` ([SCHWARTZ_1997](SCHWARTZ_1997.md)).

This page also covers the forecast functions:
- `cnf_forecast` and `cnf_predict_state` in `qf_commodity_nf`;
- `cp_forecast` and `cp_predict_state` in `qf_commodity_pair`;
- `dns_forecast` and `dns_predict_state` here.

## Model

    ln F(t, τ) = s(t_del) + L_t + S_t g1(τ) + C_t g2(τ) + e,   e ~ N(0, me_j²)
    g1(τ) = (1 − e^{−ℓτ})/(ℓτ),   g2(τ) = g1(τ) − e^{−ℓτ}

**The factors:**
- L is the long end, and L + S is the spot price (τ → 0).
- C is a hump that peaks at ℓτ ≈ 1.793.

**Dynamics** (physical measure only):
- L is a random walk with drift μ.
- S and C are Ornstein–Uhlenbeck processes with means θ_S and θ_C and
  speeds κ_S and κ_C.
- All three are correlated. The transition is exact over the actual gap
  between dates, with Q_ij = σ_iσ_jρ_ij B_{κ_i+κ_j}(Δ) and κ_L = 0.

**Seasonal:** none, or monthly in the delivery month, as in
[COMMODITY_NFACTOR](COMMODITY_NFACTOR.md).

**What it is for:**
- DNS is a statistical curve model. It has no risk-neutral measure, and
  nothing ties the loadings to the dynamics, as no-arbitrage would.
- That makes it the standard benchmark for the Gaussian factor models. With
  three factors, the two have the same number of parameters.
- Estimation is as in `qf_commodity_nf`: BFGS from three starting decays
  (0.7, 1.5, 4), with sandwich and Hessian standard errors.

## Forecasts

From the filtered mean a and covariance P at time t (the filters' `state`
and `pcov` outputs), the predicted state h years ahead is

    a_h = c + T a,   P_h = T P Tᵀ + Q

using the exact transition over [t, t+h]. This includes the seasonal
volatility, which is why `cnf_predict_state` needs t.

**Forecasting a contract:** for the contract with maturity T, the log price
at t+h has
- mean d(τ−h, t_del, t+h) + zᵀa_h;
- standard deviation √(zᵀP_h z), where τ = T − t.

The standard deviation covers uncertainty in the state and in the process,
but not measurement error: add me_j² to forecast a quoted price. Contracts
that expire before t+h give NaN.

**Pair model:** forecasts of combinations of the two curves, such as a crack
spread, follow from `cp_predict_state` and the loadings.

**Command-line forecasts:** `--forecast H` in `commodity_nf_fit` and
`commodity_dns_fit` prints, from the last date, the median price and a 90%
interval H weeks ahead for every contract still trading then.

## Results, weekly

| panel | model | log-likelihood | parameters | pricing RMSE (%) |
|---|---|---|---|---|
| CL 1983–2026, 7 contracts | N = 2 | 48,704 | 16 | |
| | DNS | 54,144 | 19 | F1 1.62, others 0–0.71 |
| | N = 3 | 54,345 | 19 | F1 1.60, others 0–0.66 |
| corn 1990–2026, 8 contracts, monthly seasonal | N = 2 | 37,424 | 19 | |
| | DNS | 39,382 | 24 | 0–1.6 |
| | N = 3 | 39,518 | 24 | 0.9–1.6 |
| NG 1990–2026, 12 contracts, monthly seasonal | N = 2 | 40,191 | 30 | 1.6–6.2 |
| | DNS | 44,652 | 35 | 1.0–3.9; degenerate |
| | N = 3 | 44,686 | 35 | 1.0–3.8; degenerate |
| | N = 2 + stochastic seasonal | 48,763 | 32 | 1.0–2.6 (F1 3.1) |

**CL.**
- DNS estimates:
  - decay ℓ 2.66, so the hump peaks at 0.68 years;
  - half-lives: slope 0.41 years, curvature 0.20 years;
  - σ_L 0.23, σ_S 0.33, σ_C 0.43.
- **Against N = 3:** with the same number of parameters, the arbitrage-free
  N = 3 model fits 200 points better. Its two transitory factors have
  half-lives of 0.94 and 0.21 years, close to DNS's slope and curvature.
  The no-arbitrage restrictions cost nothing in fit.
- **Forecasts from 2026-01-21, 13 weeks ahead:**
  - the July 2026 contract (60.0): DNS median 61.2, N = 3 median 60.6;
  - 90% intervals of about 47 to 78 for both.

**Corn.** N = 3 again beats DNS, by 136 points with the same 24 parameters.
DNS's decay of 3.18 puts its hump at 0.57 years.

**NG.** DNS degenerates exactly as N = 3 did:
- κ_S sits at its floor;
- σ is 3.6–5.9;
- the factor correlations are ±0.99;
- its log-likelihood, 44,652, is within 34 points of the degenerate N = 3.

The fault is not the term-structure shape: no three-factor curve model fits
NG. What NG needs is the moving annual cycle. The stochastic seasonal beats
both by about 4,100 points with fewer parameters.

**Run time:** 2.4 minutes for CL, 3.1 for corn and 15 for NG, with three
starts.

## Verification (`test/test_commodity_forecast.f90`)

| check | result |
|---|---|
| N-factor model with 3 factors, stochastic seasonal, seasonal volatility (K = 2) and a harmonic seasonal: prediction over h1 then h2 against h1 + h2 | 3.2e−15 |
| the same model: forecast of ln F 13 weeks ahead against Monte Carlo (x_t ~ N(a, P), 13 exact weekly transitions, 100,000 paths) | mean z 1.39; variance ratio 1.002 |
| N-factor forecast at h = 0 against the measurement equation; expired contract | 0; NaN |
| common-trend pair: forecast of commodity B's contract 26 weeks ahead by Monte Carlo | mean z −1.52; variance ratio 0.999 |
| DNS loadings: limits as τ → 0, continuity at the series switch, hump at ℓτ = 1.793 | 7.5e−10 |
| DNS forecast 13 weeks ahead by Monte Carlo; prediction over 0.1 + 0.15 against 0.25 years | mean z −0.12; variance ratio 0.999; 5e−18 |
| DNS recovery from 1,500 simulated weeks, 8 contracts, 20 parameters | converged; largest \|estimate − truth\|/se 1.42 |
