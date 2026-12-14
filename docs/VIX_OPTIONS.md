# VIX options

`qf_vix_options` prices and fits VIX option smiles one expiry at a time, using
the VIX future of the same expiry as the underlying. A VIX option and that
future settle on the same value, so the future is the martingale underlying.
Spot VIX is not tradable and mean-reverts, so it cannot serve as a
cost-of-carry underlying.

```sh
fpm run --profile release vix_options < fixtures/vix_options_mixture.txt
```

These are **smile fitters**. They take the futures price as an input and say
nothing about SPX options or VIX futures levels. For SPX consistency, see the
Heston benchmark in [VIX_FUTURES.md](VIX_FUTURES.md) (`heston_vix_option`).
Under that model ρ does not enter VIX prices, and the VIX smile slopes *down*,
unlike the market.

## Interfaces

- `vix_option_black76(side, futures, strike, maturity, rate, volatility)`
  returns the present value under the Black-76 market convention.
- `vix_option_implied_vol(side, futures, strike, maturity, rate, price)`
  returns the Black-76 implied volatility (`iv_result`). It is Black–Scholes
  with q = r.
- `vix_option_heston(side, futures, strike, maturity, rate, model)` prices
  under **Heston dynamics on the future**: dF/F = √v dW, with v a CIR process
  and corr(dW, dW_v) = ρ. With **ρ > 0**, rises in VIX come with rising
  volatility, so the right tail fattens and the smile slopes upward. It calls
  `heston_price` with spot = F and q = r.
- `fit_vix_option_heston(futures, maturity, rate, side, strike, price, start,
  lower, upper [, max_iterations])` fits one expiry's premiums. It uses
  `fit_heston_prices_staged` with a COS warm start followed by the exact
  Fourier pricer. For the test smile (σ = 4, 30 days) that takes 1.4 s,
  against 97 s for a cold Fourier fit, with identical parameters.
- `vix_option_sabr_vol`, `vix_option_sabr` and `fit_vix_option_sabr` apply
  Hagan lognormal SABR on the future. β defaults to 1.

## Practical notes

- **Calibrate per expiry.** A future becomes more volatile as expiry
  approaches, because it converges to a mean-reverting spot. One parameter
  set does not span the term structure.
- **One expiry weakly identifies κ and θ.** Over 30 days, mean reversion and
  long-run variance trade off against v0 and σ, so they often end at a bound
  (`at_bound`). The fitted smile is still usable. Fix them, or tie θ to v0,
  if you need stable parameters.
- **VIX parameters are large**: v0 and θ near (80–120%)², σ of 2–6, and
  ρ of 0.4–0.8. The CLI uses bounds v0, θ ≤ 20, κ ≤ 50, σ ≤ 30 and
  ρ ∈ (−0.95, 0.95).
- **Moment explosion.** With ρ > 0 and large σ, higher moments of F explode
  in finite time (Andersen–Piterbarg). Prices stay finite, since F is a true
  martingale, but the call wing steepens. The test checks that the Fourier
  and COS pricers agree to 1e−7 out to 3× the forward. It also checks that
  call prices out to 102 (5.7× the forward) are decreasing and convex.

## Example

The fixture holds one 30-day expiry with F = 18 and r = 4%. Its premiums come
from a mixture of two lognormals: weight 0.75 with mean 16 and volatility 60%,
and weight 0.25 with mean 24 and volatility 120%. This gives an upward-sloping
smile that is neither Heston nor SABR. Implied volatility runs from 0.78 at
strike 12, through 0.98 at the money, to 1.37 at strike 50.

| | Heston on F | SABR, β = 1 |
|---|---|---|
| fitted | v0 = 1.04, σ = 4.18, ρ = 0.69 (κ, θ at lower bounds) | α = 0.99, ν = 1.05, ρ = 0.995 (at bound) |
| max vol error, K ≤ 30 | 0.021 | 0.075 |
| max vol error, all strikes | 0.196 (K = 50) | 0.109 (K = 50) |

The mixture's call wing flattens beyond strike 35, and neither model
reproduces that. Heston fits the body much better. SABR needs ρ at its bound
to produce enough skew.

## Verification

`test/test_vix_options.f90` checks:

- Black-76 put-call parity on the future, an implied-volatility round trip,
  and rejection of invalid input.
- Heston on F: ρ = 0.6 gives a rising smile and ρ = −0.6 a falling one. With
  σ → 0 and v0 = θ, the price reduces to Black-76 at √v0.
- In the call wing, Fourier and COS agree, and prices are monotone and convex.
- Calibration from exact Heston premiums, starting at
  (0.5, 3, 0.9, 2, 0.2), recovers (0.8, 6, 0.6, 4, 0.6), and the refit smile
  matches to 1e−4 in volatility.
- A SABR round trip recovers ν and ρ to 1e−5. SABR prices equal Black-76 at
  the SABR volatility.
