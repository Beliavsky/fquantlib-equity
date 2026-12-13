# Black–Scholes with Hull–White rates

A **targeted QuantLib 1.41 port** of the European variance adjustment
in `AnalyticBSMHullWhiteEngine`. The native elemental API and dated
curve convenience wrapper are qf-equity extensions. The model assumes
constant equity volatility, constant one-factor Hull–White parameters,
and deterministic continuous dividends. It does not include fixed cash
dividends, early exercise, calibration or Greeks.

```text
fpm run --profile release bsm_hull_white_demo
fpm test --profile release test_bsm_hull_white
```

Use `qf_bsm_hull_white` and pass
`bsm_hw_parameters(equity_vol,mean_reversion,rate_vol,correlation)`.
Volatilities, rate and correlation are in decimal units; `rate_vol` is
the diffusion coefficient of the short rate, not the volatility of a
bond price. Correlation is between equity and short-rate Brownian
shocks. All three entry points are `pure elemental`.

- `bsm_hw_price(side,spot,strike,t,r,q,model)` uses flat continuous
  interest rate and dividend yield.
- `bsm_hw_discount_price(side,spot,strike,t,rate_discount,dividend_discount,model)`
  takes the two maturity discount factors directly.
- `bsm_hw_dated_price(side,spot,strike,expiry,rate_curve,dividend_curve,model)`
  uses two `qf_discount` curves with the same valuation date. It preserves
  the project’s Actual/365 Fixed convention and curve domain checks.

Pass arrays to get a strike strip, both rights, or multiple expiries.
The result contains the price, status, forward, total variance,
effective annual volatility and three variance components (equity,
rates, and the signed cross term). With `B(u)=(1-exp(-a*u))/a`,
the forward-measure total variance is the integral from 0 to expiry
of `equity_vol**2 + (rate_vol*B)**2 + 2*correlation*equity_vol*rate_vol*B`.
The terminal forward is `spot*dividend_discount/rate_discount`.
Small mean reversion uses analytic series, including `B(u)=u`
at `a=0`; zero rate volatility gives ordinary Black–Scholes. The cross term can lower total
variance relative to constant rates when correlation is negative.

The fixture covers 1,152 QuantLib prices on flat and nonflat curves,
and 72 independent prices computed by numerically integrating the
variance kernel. It checks correlation extremes, the zero-volatility
limits, and dated put–call parity. In the seven-year demo, the call
price changes by -1.814239, +0.588223, or +2.670831 per share
for correlation -0.6, 0, or +0.6, respectively, versus the
deterministic-rate price. These are synthetic values.

Optional reference regeneration: `python tools/generate_bsm_hw_fixtures.py`
with QuantLib 1.41 and SciPy. Neither is needed to build or test Fortran.
