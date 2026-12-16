# Fitting the PDV model to index history

`qf_pdv_history` fits the Guyon–Lekeufack [path-dependent volatility model](PDV.md)
to daily index returns, alone or with implied-volatility indices (VIX1D,
VIX9D, VIX, VIX3M, VIX6M). The fitted model carries the state after the last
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

**Benchmarks:** `qf_garch_fit` fits GJR-GARCH(1,1) and NAGARCH(1,1) by
maximum likelihood, ported from garch-bfgs `gjr.f90` and `nagarch.f90`. Each
uses the analytic gradient, a stationary softmax parameterization, and the
best of four starts.

- **GJR-GARCH:** h_t = ω + (α + γ·1[y < 0])y² + βh.
- **NAGARCH:** h_t = ω + α(y − θ√h)² + βh, with θ > 0 when falls raise
  variance more than rises.

## CLI

```sh
fpm run --profile release --flag "-fopenmp" pdv_history_fit -- spy_vix.csv [series.csv]
```

**Input:**
- A header row, then one row per date.
- A `SPY` column of dividend-adjusted closes.
- Any of `VIX1D`, `VIX9D`, `VIX`, `VIX3M`, `VIX6M` (a leading `^` and any case
  are allowed), for tenors of 1, 9, 30, 93 and 183 calendar days.
- VIX1D has weight 0.25 (it is short-lived and driven by scheduled events);
  the others have weight 1.
- Other columns, such as VVIX, are ignored, and blank fields are missing.

**Run order:**
1. GJR-GARCH and NAGARCH.
2. The PDV returns fit.
3. The direct VIX fit.
4. The model fit on all indices, started from the direct fit.

The first 500 returns warm up the state.

**Output:**
- Each fit's log-likelihood of the returns, its AIC = 2k − 2·log-lik (k = 4
  for the GARCH models, 9 for PDV; lower is better), and the RMSE of
  log(model/market) per index.
- For the last day: the state, the model's term structure at 1, 9, 30, 93
  and 183 days, and the market values.
- With `series.csv`: per date, the return, σ_t of each fit (the volatility
  for that day's return, i.e. from the state before it), and the market and
  model value of each index.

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
- **GJR-GARCH and NAGARCH.** On each model's own simulated returns, the fit
  reaches the truth's likelihood and lands near it. For NAGARCH, central
  differences of the likelihood confirm that the fit is a stationary point,
  which checks the analytic gradient.
