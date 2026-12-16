# Fitting the PDV model to index history

`qf_pdv_history` fits the Guyon–Lekeufack [path-dependent volatility model](PDV.md)
to daily index returns, alone or with implied-volatility indices (VIX1D,
VIX9D, VIX, VIX3M, VIX6M) and the volatility of VIX (VVIX). The fitted model carries the state after the last
return, ready for `fit_pdv_spx_vix(..., state=...)`.

## The daily model

One step of dt = 1/252 is one trading day, as in the paper:

- **Volatility:** σ_t = clip(β0 + β1R1 + β2√R2), from the state before day t.
- **Return:** r_t = σ_t√dt z_t.
- **Return factors:** R1,j ← e^{−λ dt}R1,j + (1 − e^{−λ dt})/dt · r_t.
- **Squared-return factors:** R2,j ← e^{−λ dt}R2,j + (1 − e^{−λ dt}) r_t²/dt.

Squared returns, not σ², drive R2. That way the filter on data, the
simulation and `pdv_with_history` all run the same recursion. The first
`warmup` returns only build the state; the fit uses the rest.

## Three fits

All three use BFGS from [garch-bfgs](https://github.com/beliavsky/garch-bfgs)
(`qf_bfgs`, MIT licence), over unconstrained coordinates:

- β0, β2 and the slower rate of each kernel are logs. β1 is free.
- The faster rate of each kernel is the slower plus e^p, so kernel 0 is the
  fast one.
- θ1 and θ2 are logistic.

| Fit | Objective | Measure |
|---|---|---|
| `pdv_fit_returns` | Gaussian quasi-likelihood, r_t ~ N(0, σ_t² dt) | real-world (P) |
| `pdv_fit_vix`, `pdv_vix_direct` | least squares, log VIX_t vs log 100σ_{t+1} (the paper's regression) | implied |
| `pdv_fit_vix`, `pdv_vix_model` | least squares on every index, log index vs log 100√E[mean σ² over the tenor] | pricing (Q) |

**How the model mode works:**

- The tenor in trading days is round(days × 252/365).
- The expectation is Monte Carlo from each day's state: 16 antithetic pairs
  by default, with fixed random numbers, using OpenMP across days.
- One path to the longest tenor serves every shorter tenor.
- Missing values (NaN) are skipped, so series with shorter histories are
  fine. Each tenor can be weighted.

**VVIX (optional, model mode only).** VVIX is computed like VIX, from VIX
options about 30 days out. Its square is the log-contract variance of VIX:

  VVIX² T = 2 (log E[VIX_T] − E[log VIX_T]),  T = 30 days (21 trading days).

`pdv_vvix_series` computes the model value from each day's state:

- Outer paths (antithetic pairs, 512 by default) run to T.
- From each, one antithetic pair of inner paths runs another 21 days. Their
  mean σ² is a noisy sample of VIX_T².
- VIX_T² is the regression of those samples on the cubic monomials of the
  standardized state (R1,0, R1,1, √R2,0, √R2,1), cross-fitted as in
  `pdv_vix_option_strip`: each half of the paths uses coefficients from the
  other half, so a path's own inner noise does not inflate the spread of
  VIX_T.

Pass `vvix` (NaN where missing), `vvix_weight` and `vvix_paths` to
`pdv_fit_vix`. A VVIX day costs many times as much as a day of the five VIX
tenors, so a weekly subsample is enough.

**Benchmarks:** `qf_garch_fit` fits GJR-GARCH(1,1) and NAGARCH(1,1) by
maximum likelihood, ported from garch-bfgs `gjr.f90` and `nagarch.f90`. Each
uses the analytic gradient, a stationary softmax parameterization, and the
best of four starts.

- **GJR-GARCH:** h_t = ω + (α + γ·1[y < 0])y² + βh.
- **NAGARCH:** h_t = ω + α(y − θ√h)² + βh, with θ > 0 when falls raise
  variance more than rises.

## CLI

```sh
fpm run --profile release --flag "-fopenmp" pdv_history_fit -- spy_vix.csv [series.csv | -] [price_column]
```

**Input:**
- A header row, then one row per date.
- A price column, `SPY` by default. The third argument picks another, such
  as `GSPC` for the S&P 500 index. A price index without dividends serves
  equally well for volatility. `-` as the second argument skips the series
  file.
- Any of `VIX1D`, `VIX9D`, `VIX`, `VIX3M`, `VIX6M` (a leading `^` and any case
  are allowed), for tenors of 1, 9, 30, 93 and 183 calendar days.
- VIX1D has weight 0.25 (it is short-lived and driven by scheduled events);
  the others have weight 1.
- A `VVIX` column, if present, adds the `pdv_vvix` fit.
- Other columns are ignored, and blank fields are missing.

**Run order:**
1. GJR-GARCH and NAGARCH.
2. The PDV returns fit.
3. The direct VIX fit.
4. The model fit on all indices, started from the direct fit.
5. With VVIX: the model fit on all indices plus every fifth VVIX day,
   started from step 4.

The first 500 returns warm up the state.

**Output:**
- Each fit's log-likelihood of the returns, its AIC = 2k − 2·log-lik (k = 4
  for the GARCH models, 9 for PDV; lower is better), and the RMSE of
  log(model/market) per index.
- With VVIX: market VVIX against the model VVIX of steps 4 and 5 on every
  VVIX day (mean, bias, RMSE, R², correlation of changes).
- For the last day: the state, the model's term structure at 1, 9, 30, 93
  and 183 days (and VVIX), and the market values.
- With `series.csv`: per date, the return, σ_t of each fit (the volatility
  for that day's return, i.e. from the state before it), and the market and
  model value of each index, and VVIX.

## On SPY and VIX, 1993–2026

`spy_vix.csv`, in the repository root, has daily rows from 1990-01-02 to
2026-12-15:
- `SPY`: dividend-adjusted closes, from 1993-01-29.
- `VIX`: closes, from 1990-01-02.

That gives 8527 SPY returns. VIX rows before SPY starts are not used. The fit
starts on 1995-01-24, after the 500-return warm-up. The results below come
from:

```sh
fpm run --profile release --flag "-fopenmp" pdv_history_fit -- spy_vix.csv
```

The run takes about 5 minutes with OpenMP.

| Fit | log-lik | AIC | Notes |
|---|---|---|---|
| GJR-GARCH | 26032.9 | −52057.7 | α = 0, γ = 0.187, β = 0.886 |
| NAGARCH | 26114.9 | −52221.8 | α = 0.093, β = 0.771, θ = 1.16 |
| PDV, returns | 26179.9 | −52341.7 | the two R1 kernels merge (λ ≈ 40, a 6-day half-life) |
| PDV, direct VIX | 25643.2 | −51268.4 | RMSE of log VIX 0.112 |
| PDV, model VIX | 26007.1 | −51996.1 | RMSE 0.115; R² of log VIX 0.89 |

**Returns fit.** On returns alone, PDV beats GJR-GARCH by 147
log-likelihood units and NAGARCH by 65, with five more parameters. NAGARCH
beats GJR-GARCH by 82 with the same number. By AIC the order is PDV, NAGARCH,
GJR-GARCH.
- The return kernel collapses to one fast exponential.
- The squared-return kernel keeps a fast part (λ ≈ 27) and a slow part
  (λ ≈ 4, θ2 = 0.31).
- BFGS ends with status 6, because the line search stalls along the merged
  kernel direction. The likelihood is flat there.

**VIX fits.** These fit VIX about as well as the paper's regression (R² ≈
0.9 in logs; by subperiod, 0.87 for 1995–2007, 0.93 for 2008–19 and 0.82
since 2020).
- Their likelihood of the returns is lower than the returns fit's.
- β0 and β2 absorb the variance risk premium.

**Last day.** On 2026-12-15 the state reflects a recent decline (R1 ≈ −1.4).
The model puts next-day volatility at 29.9 and 30-day expected volatility at
27.9, against a VIX of 25.4.

## The term structure: S&P 500 and five VIX tenors, 1990–2026

`spy_gspc_vix_indices.csv` adds the S&P 500 index (GSPC, from 1990) and the
other tenors, which have shorter histories:

| Index | Days fitted | From |
|---|---|---|
| VIX1D | 916 | 2023-04-24 |
| VIX9D | 4011 | 2011-01-04 |
| VIX | 8806 | 1991-12 (after warm-up) |
| VIX3M | 5137 | 2006-07-17 |
| VIX6M | 4769 | 2008-01-02 |

The file also has VVIX, used in the next section. The runs (before VVIX was
added):

```sh
fpm run --profile release --flag "-fopenmp" pdv_history_fit -- spy_gspc_vix_indices.csv series.csv GSPC
fpm run --profile release --flag "-fopenmp" pdv_history_fit -- spy_gspc_vix_indices.csv - SPY
```

On GSPC returns (9306 days, fitted from 1991-12-24):

| Fit | log-lik | AIC |
|---|---|---|
| GJR-GARCH | 29012.7 | −58017.3 |
| NAGARCH | 29078.8 | −58149.6 |
| PDV, returns | 29146.3 | −58274.5 |
| PDV, direct VIX | 28512.5 | −57007.1 |
| PDV, model, all tenors | 28978.0 | −57938.1 |

The order on returns is the same as for SPY. PDV beats NAGARCH by 67
log-likelihood units and GJR-GARCH by 134.

The model fit uses one parameter set for all five indices:

| Index | Mean log(market/model) | RMSE | R² (log levels) | Correlation of daily log changes |
|---|---|---|---|---|
| VIX1D | −0.102 | 0.232 | 0.56 | 0.55 |
| VIX9D | 0.002 | 0.145 | 0.84 | 0.74 |
| VIX | 0.022 | 0.126 | 0.87 | 0.65 |
| VIX3M | −0.011 | 0.102 | 0.89 | 0.45 |
| VIX6M | −0.006 | 0.101 | 0.85 | 0.32 |

- **Levels.** From 9 days to 6 months the model fits the levels about as
  well as it fits VIX, with almost no bias.
- **VIX1D.** Here the model is about 10% too high. The index runs to the
  next close and includes overnight and event effects that the daily model
  averages away. Its weight is 0.25.
- **Daily changes.** The model tracks daily changes well at short tenors
  but less well at long ones. Long-dated implied volatility moves on news
  that past returns do not carry.
- **Slope.** The 3-month over 9-day slope, log(VIX3M/VIX9D), has mean 0.176
  in the market and 0.183 in the model, with correlation 0.71. The model's
  slope varies less: standard deviation 0.133 against 0.168. It is inverted
  on 10% of days, against 14% for the market.
- **Slow kernel.** Once VIX3M and VIX6M constrain it, the slow
  squared-return kernel becomes slower. On SPY, λ2,1 falls from 1.94 (VIX
  only) to 1.50 (all tenors), a half-life of about 0.46 years. On GSPC it
  is 1.58.
- **SPY vs GSPC.** With SPY in place of GSPC (from 1995), the all-tenor fit
  is about as good: RMSE 0.235, 0.146, 0.118, 0.102 and 0.101 from VIX1D to
  VIX6M. Its squared-return kernel is similar too (λ2 = 17.2 and 1.50, θ2 =
  0.34). The return kernel is not.
  - GSPC merges its two parts at λ ≈ 34.
  - SPY keeps a slow part: λ1,1 = 9.2, θ1 = 0.21.

  As in the simulation test, the return kernel is the weakly identified part
  of the model.
- **Run time.** Each run takes about 15 minutes, most of it in the all-tenor
  fit. Since 2008 every day simulates 126-day paths for VIX6M.

**Last day, 2026-12-15:**

| Tenor (days) | 1 | 9 | 30 | 93 | 183 |
|---|---|---|---|---|---|
| Market | 24.06 | 26.04 | 25.40 | 25.83 | 26.10 |
| PDV model | 30.28 | 29.26 | 27.62 | 26.20 | 25.86 |

After a recent decline, the model expects front-end volatility above the
market's. It produces a downward-sloping curve, while the market's is almost
flat. The long end agrees to within 0.4 points.

## Adding VVIX, 2007–2026

VVIX starts on 2007-01-03: 5011 days, of which every fifth (1003) is
fitted, with weight 1, alongside the five VIX tenors. The `pdv_vvix` fit
starts from `pdv_model`. The run, on GSPC, also produces every result of the
previous section (about 47 minutes, most of it in `pdv_vvix`):

```sh
fpm run --profile release --flag "-fopenmp" pdv_history_fit -- spy_gspc_vix_indices.csv series.csv GSPC
```

| Fit | β0 | β1 | β2 | λ1,0 | λ1,1 | θ1 | λ2,0 | λ2,1 | θ2 | log-lik |
|---|---|---|---|---|---|---|---|---|---|---|
| `pdv_model` | 0.0343 | −0.0495 | 0.883 | 34.5 | 34.3 | 0.048 | 17.1 | 1.58 | 0.313 | 28978.0 |
| `pdv_vvix` | 0.0341 | −0.0566 | 0.875 | 35.1 | 35.0 | 0.048 | 19.0 | 1.64 | 0.313 | 29034.4 |

`pdv_vvix` stopped after 36 iterations with status 6 (no convergence): the
line search found no further decrease in the Monte Carlo objective. The
parameters move little: a stronger leverage effect (β1) and a faster
fast squared-return kernel (λ2,0).

Market VVIX against model VVIX, on all 5011 days after the warm-up:

| Fit | Mean model | Mean log(market/model) | RMSE | R² (log levels) | Correlation of log levels | Correlation of changes |
|---|---|---|---|---|---|---|
| `pdv_model` (VVIX not fitted) | 73.0 | 0.248 | 0.312 | −2.63 | 0.20 | 0.10 |
| `pdv_vvix` | 86.4 | 0.081 | 0.211 | −0.67 | 0.21 | 0.10 |

- **Level.** Fitted to the VIX indices alone, the model's VVIX is about 22%
  too low. Fitting VVIX closes most of that gap, at a small cost on the
  long tenors: VIX3M and VIX6M RMSE rise from 0.102 and 0.101 to 0.106,
  while VIX1D and VIX9D improve.
- **Dynamics.** The model's VVIX barely tracks the market's: correlation
  0.21 in levels and 0.10 in changes, and R² below zero (a constant would
  do better). Its range is similar (53 to 229 against 60 to 208) and so is
  its spread (standard deviation of logs 0.146 against 0.164), but the
  timing is different.
  - In the model, VVIX is a function of the four-factor state, which moves
    with returns. Market VVIX also moves on its own: on demand for VIX
    calls, on scheduled events, and on volatility-of-volatility shocks that
    no return path carries.
  - Market VVIX correlates 0.41 with log VIX; the model's, 0.31.
- **Returns.** The returns log-likelihood of the VVIX fit is higher than
  that of `pdv_model` (29034 against 28978), still below `pdv_returns`.

**Last day, 2026-12-15:** VVIX is 105.8 in the market, 74.7 in `pdv_model`
and 87.4 in `pdv_vvix`. The `pdv_vvix` VIX term structure, from 1 to 183
days, is 31.24, 30.18, 28.43, 26.81 and 26.36.

So VVIX pins down the average volatility of volatility. The PDV model, with
no volatility noise of its own, cannot reproduce VVIX's day-to-day
movements.

## Verification

`test/test_pdv_history.f90`, on simulated data, checks:

- **Filter.** The filter's end state matches `pdv_with_history` to 1e−12.
- **Returns fit.** 6000 days from known parameters, fitted from 10% off. The
  fit reaches a likelihood at least as high as the truth's.
  - The return kernel is weakly identified: β1 trades off against a slower
    λ1,1.
  - The filtered volatility path matches the truth's to 3% RMS.
- **Direct VIX fit.** On VIX = 100σ_{t+1} generated at the truth, it recovers
  all nine parameters to 1e−7.
- **Model VIX fit.** On 9-, 30- and 93-day indices from the model's own Monte
  Carlo, with the 93-day series starting 1000 days late, it recovers all nine
  parameters to 5e−7 and counts the observations per index correctly.
- **VVIX.** The regression VVIX (16384 paths) matches brute-force nested
  Monte Carlo (4000 outer paths, 256 inner pairs each, coded separately) to
  1%, on the calmest and the most volatile day (46 and 64 points). On 30-day
  VIX every day and VVIX every 20th day, all from the model at the truth, the
  fit recovers all nine parameters to 1e−5.
- **GJR-GARCH and NAGARCH.** On each model's own simulated returns, the fit
  reaches the truth's likelihood and lands near it. For NAGARCH, central
  differences of the likelihood confirm that the fit is a stationary point,
  which checks the analytic gradient.
