# How the volatility of VIX moves with its level

Stochastic-volatility models differ in how the volatility of variance
scales with variance. With dv = κ(θ − v) dt + σ v^γ dW, the volatility of
log v is proportional to v^(γ−1). For v = (VIX/100)², the volatility of
log VIX is therefore proportional to VIX^(2γ−2):

| γ | model | volatility of log VIX as VIX rises |
|---|---|---|
| ½ | Heston | falls, as 1/VIX |
| 1 | lognormal: Hull–White, GARCH diffusion, Bergomi, DMR with α = 1 | constant |
| 3/2 | the 3/2 model | rises, as VIX |

`qf_cev_elasticity` estimates γ from a daily history. The CLI
`vix_elasticity` applies it to the VIX.

## Method

The estimator is Gaussian quasi-maximum likelihood for the Euler
discretization:

    v_{i+1} − v_i = a + b v_i + s v_i^γ e_i,   a = κθΔt, b = −κΔt, s = σ√Δt.

- **Profiling.** For each γ, (a, b) comes from weighted least squares with
  weights v^(−2γ), and s² is the weighted mean squared residual.
- **Search.** The profile log likelihood

      l(γ) = −n/2 [ln 2π + ln s² + 1] − γ Σ ln v_i

  is maximized over a grid with steps of 0.001.
- **Interval.** The 95% interval is the likelihood-ratio set
  l ≥ max − 1.92.

`cev_fit(v, dt)` returns γ, its interval, κ, θ and σ.
`cev_profile_loglik` returns l(γ).

## Usage

```
fpm run --profile release vix_elasticity -- spy_gspc_vix_indices.csv [column]
```

The default column is VIX. The CLI prints two tables:

- **bucket:** the realized volatility of daily log VIX changes by VIX level
  at the start of the day, with the mean VVIX in each bucket;
- **cev:** the fit for 1990–2026 and for three subperiods (Δt = 1/252).

## Results: VIX, 1990-01-02 to 2026-12-15 (9310 days)

| VIX level | days | realized vol of log VIX | mean VVIX |
|---|---|---|---|
| < 13 | 1582 | 0.87 | 84.6 |
| 13–16 | 2028 | 1.01 | 87.4 |
| 16–20 | 2249 | 1.13 | 95.7 |
| 20–25 | 1839 | 1.11 | 97.1 |
| 25–30 | 874 | 1.14 | 100.8 |
| 30–40 | 529 | 1.33 | 108.3 |
| ≥ 40 | 208 | 1.66 | 109.4 |

| period | days | γ | 95% interval | κ | 100√θ | σ | vol of log VIX, VIX 40 vs 15 |
|---|---|---|---|---|---|---|---|
| 1990–2026 | 9309 | 1.13 | 1.11–1.15 | 1.89 | 25.5 | 3.80 | 1.29× |
| 1990–2007 | 4537 | 1.02 | 0.99–1.05 | 2.30 | 21.8 | 2.11 | 1.05× |
| 2008–2019 | 3020 | 1.11 | 1.07–1.15 | 2.42 | 23.9 | 4.03 | 1.24× |
| 2020– | 1750 | 1.27 | 1.21–1.34 | 1.98 | 32.0 | 7.15 | 1.71× |

- **Heston's elasticity is rejected outright.** Every interval excludes
  γ = ½. Under Heston, the volatility of log VIX would fall by a factor of
  2.7 from VIX 15 to VIX 40. The bucket table shows it rising, both
  realized and implied (VVIX).
- **Lognormal fits only before 2008.** Constant volatility of log VIX
  (γ = 1) is inside the 1990–2007 interval. Since 2008 the estimate is
  above 1, and since 2020 it is 1.27. The 1990–2026 estimate, 1.13, lies
  between lognormal and 3/2.
- **Caveats.**
  - Spot VIX is a 30-day expected variance, not the instantaneous
    variance of the models. Its jumps (crisis days) count here as
    diffusion, which inflates the high-level buckets and probably γ.
  - The Gaussian quasi-likelihood also gives the largest daily moves a
    lot of weight.
  - Treat γ ≈ 1.1–1.3 as a range rather than a point.

## Use in pricing

[DMR](DMR.md) takes powers α, β ∈ [½, 3/2], so a joint fit can choose the
elasticity itself. Alternatively, holding α at a historical value (lower
bound = upper bound) sets the elasticity from history and lets the options
fit the rest. With η2 = 0, v′0 = θ and α = 1, DMR is the mean-reverting
lognormal (GARCH diffusion) variance of Hull–White type. The 1987
Hull–White model itself has no mean reversion in variance, which the VIX
futures curve contradicts (see [VIX_FUTURES_HISTORY.md](VIX_FUTURES_HISTORY.md)).

## Verification

`test/test_cev_elasticity.f90` simulates 160,000 daily steps of the
discrete model with κ = 4 and θ = 0.04, and a volatility of log v of 1 at
θ. It checks three elasticities:

| true γ | estimate | 95% interval |
|---|---|---|
| ½ | 0.499 | 0.490–0.508 |
| 1 | 0.998 | 0.988–1.007 |
| 1.2 | 1.195 | 1.186–1.205 |

In each case σ is within 2% of the truth and θ within 1%. Each estimate
is the profile maximum.
