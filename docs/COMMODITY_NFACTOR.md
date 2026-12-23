# N-factor commodity futures model with seasonality

`qf_commodity_nf` and `commodity_nf_fit` fit the N-factor Gaussian model of
Cortazar and Naranjo (2006) to weekly futures panels by Kalman filter (the
`qf_kalman` filter and panels of [SCHWARTZ_1997](SCHWARTZ_1997.md)), with a
deterministic seasonal in the delivery month and optionally a stochastic one.

    ln S_t = x_1 + ... + x_N + s(t)
    P:  dx_1 = mu dt + sigma_1 dW_1,   dx_i = -kappa_i x_i dt + sigma_i dW_i  (i >= 2)
    Q:  each drift loses lambda_i,     dW_i dW_j = rho_ij dt
    ln F(t,T) = s(t_del) + sum_i e^{-k_i tau} x_i + mu tau - sum_i lambda_i B_{k_i}(tau)
                + 1/2 sum_ij sigma_i sigma_j rho_ij B_{k_i+k_j}(tau)

Here k = (0, κ_2, …, κ_N) and B_k(T) = (1 − e^{−kT})/k, with B_0 = T. The
transition over the gap between dates is exact.

- **What N means.**
  - N = 1: a geometric random walk.
  - N = 2: Schwartz–Smith (2000), equivalent to Schwartz's (1997) model 2 (the test checks this exactly).
  - N = 3 and 4: further mean-reverting factors, as in Cortazar–Schwartz (2003) and Cortazar–Naranjo.
- **Identification.**
  - κ_2 < κ_3 < … is imposed (κ_2 ≥ 0.001).
  - The correlation matrix is kept positive definite by building it as L Lᵀ, with each row of L normalized.
  - μ, the λ_i and the factor volatilities are estimated together. As in Schwartz, the drifts μ and λ_1 are weakly identified.
- **Seasonal** (`--seasonal`):
  - `monthly`: one value per delivery month that occurs in the panel. The values sum to zero over those months; corn, for example, has only March, May, July, September and December.
  - `hK`: K harmonics, up to 5. With mid-month delivery the sixth sine is identically zero, and `monthly` is then the full seasonal anyway.
- **Measurement and estimation.** Measurement error, the likelihood,
  starting points and standard errors work as in `qf_schwartz97`. The
  gradient tolerance is 1e−5 on the mean log-likelihood.
- **Stochastic seasonal** (`--stochastic-seasonal`): two more states y_c and
  y_s. They are independent Ornstein–Uhlenbeck processes (speed κ_s,
  volatility σ_s, no risk premium), so the amplitude and phase of the annual
  cycle move around s:

      ln S_t gains y_c cos 2πt + y_s sin 2πt
      ln F   gains e^{−κ_s τ}(y_c cos 2πt_del + y_s sin 2πt_del) + ½ σ_s² B_{2κ_s}(τ)

  The variance term does not depend on the delivery month, because
  cos² + sin² = 1. The factor adds two parameters.
- **Seasonal volatility** (`--seasonal-vol K`, K = 1 to 3): the variance of
  every price factor varies with calendar time, following Back, Prokopczuk
  and Rudolf (2013), who put the seasonal in calendar time:

      σ_i² v(t),   v(t) = 1 + Σ_h a_h cos 2πht + b_h sin 2πht

  - σ_i is the year-average volatility, and v > 0 is checked on a daily grid.
  - B_k(·) becomes V_k(t0, t1) = ∫ e^{−k(t1−u)} v(u) du, which is closed
    form:

        V_k(t0, t1) = B_k(t1 − t0) + Σ_h [a_h Re + b_h Im] of (e^{iω_h t1} − e^{−k(t1−t0)} e^{iω_h t0})/(k + iω_h)

  - The transition covariance uses V over [t, t+Δ], and the convexity term
    of ln F uses V over [t, t+τ]. Futures therefore depend on the date as
    well as on τ.
  - The report compares the model's volatility by calendar month with the
    sample volatility of weekly log changes of the first contract (weeks
    without a roll). Both are shown relative to the year average.
- **Holdout** (`--holdout j,...`): those tenors stay out of the likelihood
  and are priced at the filtered state, Schwartz's out-of-sample test.
- **Output.**
  - The estimates, half-lives ln 2/κ, and the seasonal by delivery month.
  - Per tenor:
    - the model volatility of ln F, which shows the Samuelson effect;
    - the measurement standard deviation;
    - the pricing errors at the filtered state;
    - the one-step prediction errors.

```
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\C.csv c:\data\futures_panels\c_weekly.txt --tenors 1,2,3,4,5,6,7,8 --rates c:\data\futures_panels\irx.csv --start 1990-01-01
fpm run --profile release commodity_nf_fit -- c:\data\futures_panels\cl_weekly.txt 3 --start 1990-01-01 --holdout 6,7
fpm run --profile release commodity_nf_fit -- c:\data\futures_panels\c_weekly.txt 3 --seasonal monthly
fpm run --profile release commodity_nf_fit -- c:\data\futures_panels\ng_weekly.txt 2 --seasonal monthly --starts 1
```

The panels are built from licensed Bloomberg data and stay outside the
repository. Their commands are in [SCHWARTZ_1997](SCHWARTZ_1997.md);
single-letter roots such as corn (C_H26) are handled.

## Results, weekly, 1990–2026

### CL, contracts F1 F3 F5 F7 F9 F12 F18

| N | log-likelihood | parameters | half-lives (years) | pricing RMSE F1 / F3 / F9 / F12 / F18 (%) |
|---|---|---|---|---|
| 1 | 25,658 | 10 | – | 7.4 / 4.1 / 1.5 / 3.2 / 5.9 |
| 2 | 43,431 | 14 | 0.60 | 2.8 / 0.7 / 0.0 / 0.4 / 1.6 |
| 3 | 48,907 | 19 | 0.96, 0.20 | 1.7 / 0.0 / 0.1 / 0.0 / 0.7 |

**Out of sample.** Fitted on F1–F9 only, and pricing the held-out F12 and F18:

| N | F12 RMSE (%) | F18 RMSE (%) |
|---|---|---|
| 2 | 0.81 | 2.22 |
| 3 | 0.36 | 1.32 |

- **The third factor earns its place.** It adds 5,476 log-likelihood points
  for 5 parameters and halves the long-end errors, in sample and out.
- **The factors.** The level factor has volatility 20%, the two transitory
  factors 30% and 25%. The volatility of ln F falls from 38% at one month to
  22% at 18 months.
- **Matches the earlier models.** N = 2 reproduces the Schwartz model-2
  log-likelihood (43,430.7) and κ = 1.148, and N = 1 that of the random-walk
  limit of model 1.
- **Caveat.** The N = 2 holdout fit stopped without formally converging.
- **Run time:** 25 s to 80 s per fit.

### Corn (C), the first 8 contracts (delivery in March, May, July, September and December)

| model | log-likelihood | parameters | pricing RMSE, contracts 2–8 (%) |
|---|---|---|---|
| N = 2, no seasonal | 33,784 | 15 | |
| N = 2, monthly | 37,424 | 19 | |
| N = 3, monthly | 39,518 | 24 | 0.9–1.6 |
| N = 2, monthly + stochastic seasonal | 43,552 | 21 | 0.0–1.3 |
| N = 3, monthly + stochastic seasonal | 45,999 | 26 | 0.0–1.1; factors 2 and 3 degenerate |

**Seasonal**, N = 2 (N = 3 is within 0.06):

| Mar | May | Jul | Sep | Dec |
|---|---|---|---|---|
| +0.1% | +1.1% | +1.7% | −1.2% | −1.7% |

- **The old-crop/new-crop pattern.** July is the last old-crop delivery
  before harvest, and December the first new-crop one.
- **What each addition is worth.** The seasonal adds 3,640 log-likelihood
  points for 4 parameters, and a third factor 2,095 more.
- **The stochastic seasonal is worth more than a third factor.** It adds
  6,128 points for 2 parameters, against 2,095 for the third factor's 5.
  - Half-life 0.9 years.
  - Stationary s.d. 2.6% for each of y_c and y_s.
  - With it, a third factor degenerates (σ_2 ≈ σ_3 ≈ 1, ρ_23 = −0.99), so
    N = 2 is the model to use.
- **Its two-factor parameters:** σ_1 0.137, σ_2 0.309, κ_2 0.70 (half-life
  1.0 year), ρ_12 −0.18.

### Natural gas (NG), the first 12 contracts

| model | log-likelihood | parameters | pricing RMSE (%) |
|---|---|---|---|
| model 2, 2 harmonics ([SCHWARTZ_1997](SCHWARTZ_1997.md)) | ≥ 40,010 | 23 | 2.0–6.1 |
| N = 2, monthly | 40,191 | 30 | 1.6–6.2 |
| N = 3, monthly | 44,686 | 35 | 1.0–3.8; degenerate fit |
| N = 2, monthly + stochastic seasonal | 48,763 | 32 | 1.0–2.6 (F1 3.1) |

**Seasonal**, N = 2:

| Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|
| +12.0% | +8.4% | +2.5% | −5.0% | −5.9% | −5.3% | −4.4% | −4.0% | −4.2% | −3.0% | +2.3% | +9.0% |

- **The shape of the seasonal is not the problem.** Monthly dummies gain
  only 180 log-likelihood points over two harmonics, and the errors stay at
  2–6%.
- **The three-factor fit is degenerate.** κ_2 ≈ κ_3 (0.88 and 0.95), the two
  factors' volatilities are 38 and 37, and their correlation is −0.9999. The
  nearly cancelling pair approximates a hump-shaped loading (like τ e^{−κτ})
  that a sum of exponentials cannot give otherwise. Its parameters are not
  interpretable, though the likelihood gain (+4,495) is real.
- **What NG needs is the stochastic seasonal.**
  - It adds 8,572 log-likelihood points for 2 parameters.
  - It beats the degenerate three-factor fit by 4,077 points with 3 fewer
    parameters.
  - It cuts pricing errors to 1–2.6%.
  - Its parameters: half-life 1.1 years, stationary s.d. 6.4% for each of
    y_c and y_s.
  - The two price factors become well behaved: σ_1 0.198, σ_2 0.529,
    κ_2 1.62, ρ_12 −0.12.
- **The winter premium moves.** The filtered January-over-July delivery
  premium varies around its fixed part of 18.5%:

  | 5-year average | mean | min | max |
  |---|---|---|---|
  | 1990–94 | 36% | 1% | 98% |
  | 1995–99 | 15% | 0% | 36% |
  | 2000–04 | 13% | 4% | 37% |
  | 2005–09 | 19% | 3% | 69% |
  | 2010–14 | 3% | −6% | 14% |
  | 2015–19 | 9% | −1% | 36% |
  | 2020–24 | 25% | 3% | 73% |

  2010–14 was the shale and storage glut.
- **Run time:** 1.7 minutes for N = 2, 1.8 minutes with the stochastic
  seasonal, and 9.4 minutes for N = 3.

### Seasonal volatility

Each fit adds `--seasonal-vol` to the best model above. "Gain" is the
log-likelihood gain over that model.

| commodity | base model | gain | parameters | BIC change |
|---|---|---|---|---|
| corn | N = 2, monthly + stochastic seasonal | +95.3 | +4 (K = 2) | −152 |
| NG | N = 2, monthly + stochastic seasonal | +27.7 | +4 (K = 2) | −15 |
| CL, 1983–2026 | N = 2 | +47.2 | +2 (K = 1) | −75 |

Model volatility by calendar month, relative to the year average, with the
sample ratio for the first contract on the second line of each pair:

|  | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| corn, model | 0.76 | 0.79 | 0.89 | 1.04 | 1.18 | 1.26 | 1.24 | 1.15 | 1.01 | 0.89 | 0.82 | 0.78 |
| corn, F1 data | 0.90 | 0.73 | 0.96 | 0.89 | 0.92 | 1.46 | 1.41 | 0.96 | 0.95 | 1.00 | 0.75 | 0.76 |
| NG, model | 1.17 | 1.06 | 0.95 | 0.90 | 0.94 | 0.98 | 0.96 | 0.89 | 0.87 | 0.95 | 1.09 | 1.18 |
| NG, F1 data | 1.28 | 1.00 | 0.84 | 0.78 | 0.80 | 0.86 | 0.99 | 1.04 | 0.90 | 0.92 | 1.09 | 1.33 |
| CL, model | 1.01 | 1.00 | 0.99 | 0.98 | 0.98 | 0.98 | 0.99 | 1.00 | 1.01 | 1.02 | 1.02 | 1.02 |

- **Corn.** The seasonal volatility is large and clearly significant
  (vcos1 −0.50, t ≈ 9). Volatility in June and July is 1.6 times that in
  December and January: summer weather decides the crop. The other
  parameters barely move.
- **NG.** The peak is in December and January, 1.35 times the September
  trough, and the second harmonic gives a small summer bump (the cooling
  season, the hurricane season).
  - The gain is smaller, because the stochastic seasonal already absorbs
    much of the winter variation.
  - Pricing errors are unchanged, at 1–2.5%.
- **CL.** Its ±4% is statistically significant but economically nil, as a
  control commodity should be. The data's March–April bump comes from one
  year, 2020.
- **Why the gains are small.** The likelihood is dominated by the
  cross-section of 8 to 12 prices a week. The seasonal-volatility parameters
  are identified only by the weekly variance.
- **Why it matters anyway.** For option pricing the effect is first order. A
  six-month corn option expiring at the end of August has 1.7 times the
  variance of one expiring at the end of February: the mean of v over the
  option's life is 1.26 against 0.74, about 30% more volatility.
- **Run time:** 5.4 minutes for the NG fit, which took 12.6 minutes before
  two speedups.
  - In each price, e^{−(k_i+k_j)τ} is the product of the loadings already
    computed, and each factor pair is evaluated once.
  - e^{iω_h t} for h ≥ 2 is a power of the h = 1 value, so each price needs
    only two sin/cos evaluations.
  - The Kalman update keeps P exactly symmetric, by writing the rank-one
    update as P − (pz_l pz_j)/f, so it no longer needs a symmetrizing pass.
  - One log-likelihood call on NG now takes about 20 ms (77 ms before) with
    seasonal volatility and 15 ms (35 ms before) without.
  - The rest of the time is the number of calls: central-difference
    gradients for 36 parameters, and a finite-difference Hessian for the
    standard errors, about 2.8 minutes.

## Verification

`test/test_commodity_nf.f90`:

| check | result |
|---|---|
| N = 2 against Schwartz's model 2 under the state map: ln F at 12 maturities, and the weekly transition mean and covariance | 9e−16 |
| three correlated factors: F = E^Q[S_T] by Euler Monte Carlo (100,000 paths, 400 steps) | z 1.07 |
| monthly seasonal over 5 delivery months: zero sum, absent months 0, vector round trip | 1e−17 |
| N = 3 with a monthly seasonal: recovery from 1,500 simulated weeks, 8 tenors, 31 parameters | converged; largest \|estimate − truth\|/se 1.47 |
| one factor plus the stochastic seasonal: F = E^Q[S_T] by Euler Monte Carlo | z 0.54 |
| N = 2 with monthly and stochastic seasonals: recovery from 1,500 simulated weeks, 12 monthly contracts, 32 parameters | converged; largest \|estimate − truth\|/se 1.59 |
| seasonal volatility, K = 3: the transition covariance and ln F against term-by-term V_k | 1.6e−14 |
| seasonal volatility, K = 2: V_k against composite Simpson, for k from 0 to 25, Δ from 1 week to 4.3 years, and three start dates | 6.4e−12 relative |
| N = 2 with seasonal volatility (amplitude 0.67): F = E^Q[S_T] by Euler Monte Carlo over 1.3 years, from late February | z 0.21 |
| N = 2 with seasonal volatility, K = 1: recovery from 1,500 simulated weeks, 8 contracts, 17 parameters | converged; largest \|estimate − truth\|/se 1.56 |

## Next

- **Two-commodity fits** are in [COMMODITY_PAIR](COMMODITY_PAIR.md).
- **Forecasts** (`cnf_forecast`, `--forecast H`) and the dynamic Nelson–Siegel
  benchmark are in [COMMODITY_DNS](COMMODITY_DNS.md).
- **Options on futures** are in [COMMODITY_OPTIONS](COMMODITY_OPTIONS.md).
- **Level-dependent volatility** of futures returns is studied in
  [COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md).
