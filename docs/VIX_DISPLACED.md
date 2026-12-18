# VIX as a displaced lognormal process

`qf_vix_displaced` models VIX with a floor c:

    VIX_t = c + exp(x_t),   dx = κ(μ − x) dt + σ dW.

The volatility of VIX in points is σ(VIX − c) rather than σ·VIX, and
c + e^μ is the median level. Parameters: `displaced_vix(c, kappa, mu, sigma)`.

## Why a floor

- **History.** The volatility of log VIX rises with its level (see
  [VIX_ELASTICITY.md](VIX_ELASTICITY.md)). The volatility of log(VIX − c)
  is roughly flat for c near 6. VIX has never closed below 9.14.
- **Theory.** Mean-reverting variance models imply a floor. In Heston,
  VIX² = θ(1 − w) + w v with w = (1 − e^(−κτ))/(κτ) and τ = 30 days, so as
  v → 0, VIX stays above 100√(θ(1 − w)). With θ = 0.04 that floor is 4.0,
  5.6 and 7.7 for κ = 1, 2 and 4. The displaced model is a one-factor
  reduced form of this, for work on VIX alone.
- **Smile.** The local Black volatility σ(F − c)/F rises with the level, so
  the Black smile of VIX options slopes up, as observed. With σ = 1.3 and
  c = 6 at three months: 0.59, 0.61, 0.63 and 0.66 at 0.9, 1, 1.2 and
  1.5 F.

## Functions

| function | what |
|---|---|
| `displaced_fit(vix, dt [, c_min])` | maximum likelihood: c with a 95% likelihood-ratio interval, κ, μ, σ, log-likelihood gain over c = 0 |
| `displaced_profile_loglik(vix, c)` | the profile log likelihood l(c) |
| `displaced_moments(p, vix0, tau, m, s2)` | mean and variance of ln(VIX_τ − c) |
| `displaced_future(p, vix0, tau)` | F = c + exp(m + s²/2) |
| `displaced_call`, `displaced_put` | undiscounted; Black on F − c and K − c with total deviation s (F − K if K ≤ c) |
| `displaced_implied_vol(price, F, K, c, tau)` | shifted Black volatility (c = 0 gives ordinary Black) |
| `displaced_fit_curve(vix0, tau, fut, c, sigma)` | one day's futures curve: (κ, μ) with c and σ held |

### Estimation

x is a Gaussian AR(1) at spacing Δt, with b = e^(−κΔt). For each c the
conditional likelihood is ordinary least squares. Adding the Jacobian of
VIX → x gives the profile

    l(c) = −n/2 [ln 2π + ln s² + 1] − Σ ln(VIX_i − c).

It is maximized on a grid with steps of 0.01 below the smallest level,
with a likelihood-ratio interval l ≥ max − 1.92.

### Futures curve

With c and σ held, ln(F_i − c) − s_i²/2 − x₀e^(−κτ_i) = μ(1 − e^(−κτ_i))
is linear in μ. So κ is a one-dimensional search (a log grid on
[0.01, 100], then golden section) on the squared errors in VIX points.
Spot VIX is the initial value and is matched exactly.

## Results on VIX history, 1990–2026

`fpm run --profile release vix_elasticity -- spy_gspc_vix_indices.csv`
prints the `displaced` rows. Weekly (Wednesday) fits:

| period | c | 95% interval | κ | half-life (days) | median level | σ | log-lik gain over c = 0 |
|---|---|---|---|---|---|---|---|
| 1990–2026 | 6.2 | 5.4–6.8 | 4.1 | 61 | 17.7 | 1.47 | 52 |
| 1990–2007 | 4.9 | 3.4–6.0 | 2.9 | 87 | 17.6 | 1.07 | 13 |
| 2008–2019 | 5.7 | 4.1–6.9 | 4.3 | 59 | 17.2 | 1.61 | 12 |
| 2020– | 9.9 | 8.7–10.7 | 8.6 | 30 | 19.0 | 2.44 | 27 |

Daily fits give c = 6.3 (6.0–6.6) overall, with the same pattern by
period (4.7, 6.2, 10.1).

Weekly volatility of log(VIX − 6.16) by VIX level, against log VIX:

| VIX level | < 13 | 13–16 | 16–20 | 20–25 | 25–30 | 30–40 | ≥ 40 |
|---|---|---|---|---|---|---|---|
| log(VIX − c) | 1.55 | 1.57 | 1.43 | 1.25 | 1.38 | 1.43 | 1.32 |
| log VIX | 0.80 | 0.94 | 0.94 | 0.91 | 1.04 | 1.14 | 1.14 |

- **c = 0 is rejected decisively** in every period. Over the whole sample,
  the floor is about 6.
- **The floor has risen.** Since 2020 it is about 10, with the period's
  lowest VIX at 11.86. c is a slowly moving quantity, plausibly tied to
  the level of variance and its risk premium, not a constant. A pricing
  application should take c from recent data or from options.
- **Lognormal vs displaced.** At the fitted c, the volatility of
  log(VIX − c) is close to flat, falling a little with the level. The
  volatility of log VIX rises from 0.80 to 1.14.

## Futures curve fits, 2013–2025

`vix_futures_history` (see [VIX_FUTURES_HISTORY.md](VIX_FUTURES_HISTORY.md))
fits each day's monthly futures with c = 6.2 and σ = 1.5 held. These are
the same days as the Heston fits. RMSE is over the futures in VIX points:

| | 10% | 25% | median | 75% | 90% |
|---|---|---|---|---|---|
| displaced κ | 0.46 | 2.15 | 4.32 | 7.12 | 14.7 |
| displaced median level c + e^μ | 9.6 | 15.8 | 17.6 | 20.0 | 24.6 |
| displaced RMSE | 0.11 | 0.15 | 0.22 | 0.31 | 0.53 |
| Heston RMSE (v₀, κ, θ free; σ = 0.6) | 0.10 | 0.13 | 0.19 | 0.25 | 0.48 |

- **Fit quality.** With two free parameters, and spot matched exactly,
  the displaced model fits the curve about as well as Heston with three:
  a median 0.22 against 0.19 points.
- **Risk-neutral median level.** It is about 17.6, close to the
  historical 17.7.
- **The low decile of the median level (9.6)** comes from days when κ is
  small and μ is poorly determined. Futures alone trade κ against μ, as
  they trade κ against θ in Heston.

## Limits

- **One factor.** The model cannot produce both the fast decay of short
  futures volatility and the slow decay of long (see the maturity fits in
  [VIX_FUTURES_HISTORY.md](VIX_FUTURES_HISTORY.md)).
- **Upper wing.** It flattens at high strikes: the local Black volatility
  levels off at σ. Steep upper wings need stochastic vol-of-vol or upward
  jumps. [VIX_NIG.md](VIX_NIG.md) drives the same model with NIG shocks,
  which steepens the upper wing while keeping the future finite.
- **No link to the SPX.** For joint SPX/VIX work use the variance models
  ([DMR](DMR.md), [Cont–Kokholm](CONT_KOKHOLM.md)), where the floor comes
  from θ and κ.

## Verification

`test/test_vix_displaced.f90`:

- **Estimation.** 40,000 exact weekly steps with κ = 3, σ = 1.2 and a
  median of 14. With c = 6 the estimate is 5.94 (5.77–6.10). With c = 0 it
  is −0.10 (−0.27–0.07), searching from c = −3. κ, μ and σ are near the
  truth, and the estimate is the profile maximum.
- **Pricing.**
  - Futures and calls match Simpson integration over the normal law to
    1e-8 relative; the call is integrated from the payoff's kink.
  - Put-call parity holds, and the shifted Black implied volatility
    equals s/√τ.
  - c = 0 reproduces Black's formula, and the Black smile slopes up for
    c > 0.
- **Curve.** A curve generated by the model is refitted to 3e-15.

The worst relative pricing error is 2e-12.
