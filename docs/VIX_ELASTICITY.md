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

The default column is VIX. The CLI prints three tables:

- **calendar:** weekday and holiday effects (see below);
- **bucket:** the realized volatility of log VIX by VIX level at the start
  of the change, from daily and from Wednesday-to-Wednesday changes, with
  the mean VVIX;
- **cev:** the fit for 1990–2026 and three subperiods, from daily data
  (Δt = 1/252) and from Wednesdays only (Δt = 1/52).

## Results: VIX, 1990-01-02 to 2026-12-15 (9310 days)

| VIX level | daily: vol of log VIX | weekly (Wed–Wed): vol of log VIX | mean VVIX |
|---|---|---|---|
| < 13 | 0.87 | 0.80 | 84.6 |
| 13–16 | 1.01 | 0.94 | 87.4 |
| 16–20 | 1.13 | 0.94 | 95.7 |
| 20–25 | 1.11 | 0.91 | 97.1 |
| 25–30 | 1.14 | 0.99 | 100.8 |
| 30–40 | 1.33 | 1.14 | 108.3 |
| ≥ 40 | 1.66 | 1.14 | 109.4 |

| period | γ, daily (95% interval) | γ, Wednesdays (95% interval) |
|---|---|---|
| 1990–2026 | 1.13 (1.11–1.15) | 0.94 (0.90–0.99) |
| 1990–2007 | 1.02 (0.99–1.05) | 1.05 (0.98–1.12) |
| 2008–2019 | 1.11 (1.07–1.15) | 0.85 (0.78–0.92) |
| 2020– | 1.27 (1.21–1.34) | 0.94 (0.83–1.05) |

- **Heston's elasticity is rejected at every sampling frequency.** Every
  interval excludes γ = ½. Under Heston, the volatility of log VIX would
  fall by a factor of 2.7 from VIX 15 to VIX 40. Instead it rises: realized
  vol from daily and from weekly changes, and VVIX.
- **The daily estimate overstates γ.** Daily changes contain short-lived
  moves, larger at high VIX, that are reversed within days. Some of that
  is the calendar pattern below, and some is crisis noise. Daily changes
  are negatively autocorrelated (−0.09). From Wednesday to Wednesday the
  high-level buckets lose most of their excess, and γ falls to about 0.94.
- **Over the horizons that matter for options, lognormal is about right.**
  The weekly intervals include 1 or lie just below it. Since 2008 the
  weekly estimate is below 1 (0.85), while the daily estimate is above 1.
  The earlier daily-only reading of "γ ≈ 1.1–1.3, between lognormal and
  3/2" does not survive sampling once a week.
- **Caveats.**
  - Spot VIX is a 30-day expected variance, not the instantaneous
    variance of the models.
  - A model with a fast and a slow factor, such as [DMR](DMR.md), would
    itself show more daily than weekly volatility. So part of the
    daily–weekly gap may be the fast factor rather than noise.

## Calendar effects

VIX annualizes option-implied variance over calendar time, but variance is
realized mostly on trading days. Weekend and holiday calendar days carry
little variance, and option prices fall into them. So VIX drifts down
before a weekend and jumps back after it. Mean daily change in log VIX,
1990–2026:

| day | days | mean change | t |
|---|---|---|---|
| Monday (over a 2-day weekend) | 1690 | +1.68% | +9.3 |
| Tuesday | 1741 | −0.64% | −4.3 |
| Wednesday | 1890 | −0.58% | −3.9 |
| Thursday | 1788 | +0.11% | +0.7 |
| Friday (before a 2-day weekend) | 1637 | −1.00% | −5.7 |
| day before a 3-day weekend | 237 | −1.42% | −4.3 |
| over a 3-day weekend | 237 | +4.68% | +10.1 |

Relative to a centered 21-day mean of log VIX, the level is highest on
Monday and lowest on Friday:

| | Mon | Tue | Wed | Thu | Fri |
|---|---|---|---|---|---|
| level vs 21-day mean | +0.87% (t 4.2) | +0.33% (t 1.8) | −0.15% | −0.01% | −0.96% (t −4.8) |

- **Weekday pattern.** VIX rises over the weekend, falls through the week,
  and falls most on Friday. The level runs about 1.8% higher on Monday
  than on Friday.
- **Holidays.** Before a 3-day weekend the dip is larger (−1.4%), and the
  rebound across it is almost three times a normal Monday's (+4.7%).
- **Horizon.** The effect scales roughly with one over the horizon, as a
  fixed number of low-variance calendar days in the window would imply:

  | index | horizon | Monday | Friday |
  |---|---|---|---|
  | VIX9D | 9 days | +5.9% | −4.1% |
  | VIX | 30 days | +1.7% | −1.0% |
  | VIX3M | 93 days | +0.4% | −0.2% |

  Over a 3-day weekend, VIX9D rises 13.5%.
- **Since 2014.** The pattern is weaker but still significant. SPX weekly
  options entered the VIX calculation in 2014.

### Should models account for it?

- **Pricing VIX futures and options: hardly at all.**
  - They settle on Wednesday mornings (the special opening quotation).
    Wednesday's level is within 0.15% of its 21-day mean, so the
    settlement-day effect is constant and close to zero.
  - A joint fit on one date takes SPX and VIX quotes from the same close,
    which carry the same calendar marking, so the fit stays consistent.
  - An expiry moved by a holiday shifts the settlement by about 1%, a
    small fraction of one day's VIX volatility (about 6%).
- **Short horizons: yes.** VIX9D, VIX1D and SPX options within a week or
  two of expiry should run on a trading-day clock, or one where weekends
  and holidays carry a fraction of a day's variance. The pricers here
  measure time in calendar years. A Friday quote for a Monday expiry then
  counts three days of variance where the market prices about one.
- **Spot VIX as a model input: yes, mildly.**
  - The daily Heston curve fits in
    [VIX_FUTURES_HISTORY.md](VIX_FUTURES_HISTORY.md) use spot VIX as the
    τ = 0 point. On a Friday it sits about 1% low, and before a holiday
    more, while the futures settle on Wednesdays.
  - Removing the weekday pattern, or giving the spot point less weight,
    avoids reading the calendar as mean reversion.
- **Time-series estimation: yes.**
  - The pattern is predictable, so it is not risk. In daily data it
    produces negative autocorrelation (−0.087 for daily changes, −0.073
    after removing the average pattern) and extra variance (3% of the
    mean squared daily change).
  - Estimates of vol of vol, elasticity and mean reversion from daily
    spot VIX, such as the PDV fits to VIX indices, VVIX against realized
    vol, and the daily γ above, are biased by it and by the related
    short-lived noise.
  - Sampling once a week on the same weekday (Wednesday, to match
    settlement) removes it, at the cost of fewer observations.
  - Alternatively, model the log level as a seasonal pattern (weekday and
    holiday dummies) plus the stochastic part.

Whether VIX futures price these and annual effects, and what that means for
carry, is in [VIX_FUTURES_SEASONALITY.md](VIX_FUTURES_SEASONALITY.md).

A floor on VIX, VIX = c + lognormal, makes the volatility of log(VIX − c)
flat across levels for c ≈ 6; see [VIX_DISPLACED.md](VIX_DISPLACED.md).

## Use in pricing

[DMR](DMR.md) takes powers α, β ∈ [½, 3/2], so a joint fit can choose the
elasticity itself. Alternatively, holding α at a historical value (lower
bound = upper bound) sets the elasticity from history and lets the options
fit the rest. The weekly estimate, about 0.94–1, supports the lognormal
α = 1. With η2 = 0, v′0 = θ and α = 1, DMR is the mean-reverting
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
