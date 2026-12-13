# European Heston–Hull–White

This is a targeted Fortran port of the Fourier adjustment in QuantLib 1.41's
[AnalyticHestonHullWhiteEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/analytichestonhullwhiteengine.hpp).
The shared-strike interface reuses qf-equity's Fourier quadrature and is a
qf-equity extension. See [license and attribution](../licenses/quantlib-heston-hull-white.txt).

The stock and variance shocks retain the Heston correlation. The short-rate
shock is independent of **both**. Only European vanilla options are supported.
There is no cash-dividend schedule, stochastic-rate early exercise, calibration,
or stock–rate correlation in this engine.

## Fortran API

Use `qf_heston`:

- `heston_hw_price(side, spot, strike, maturity, rate, dividend_yield, model, hw [, tolerance])`
  is pure elemental and returns a `heston_result`.
- `heston_hw_price_strip(side, spot, strike, maturity, rate, dividend_yield, model, hw, out, evaluations, fallbacks
  [, tolerance] [, fast_quadrature])` is pure. It shares the frequency grid and
  characteristic-function evaluations across a mixed strip of puts and calls.
  Check the status on each result; the tolerances, errors and counts use the
  same conventions as the existing Heston routines.
- `model` is a `heston_parameters`; `hw` is a
  `heston_hw_rate_parameters(mean_reversion, rate_vol)`. Times are in years,
  rate volatility is in decimal rate units per square-root year, and `rate`
  and `dividend_yield` are continuously compounded. Only the discount factors
  at expiry matter for this model; the scalar rate/yield inputs can be the
  equivalent zero rates for that expiry.

## Calculation and limits

Let `B(s)=(1-exp(-a*s))/a`, with `B(s)=s` at `a=0`. The variance of the
integrated centered short rate is `W_r=eta^2 * integral(B(s)^2, s=0..T)`.
With independent rate shocks this gives an additional Gaussian log-return
under the expiry-forward measure, standardized to preserve the forward.
The cash-tilted and stock-tilted characteristic functions gain log factors
`0.5*W_r*(-u^2-i*u)` and `0.5*W_r*(-u^2+i*u)`, respectively. The
risk-free and dividend discount factors still determine the forward and
discounting; simply adding rate variance to Heston's initial or long-run
variance does not give the same result.

Zero rate volatility recovers existing Heston prices. With deterministic
equity variance, the pricer uses Black with the exact integrated equity
variance plus `W_r`. This includes pure rate volatility when equity variance
is identically zero.

## Try it

```sh
fpm run --profile release heston_hw_demo
fpm test --profile release test_heston_hw
```

The fixture compares 480 prices to QuantLib 1.41 over 91 days, two years,
and seven years, across two Heston parameter sets, positive and negative
initial rates, and multiple short-rate volatilities and mean reversions.
The tests also check put–call parity, scalar and shared-strip agreement,
both limiting models, expiry and invalid inputs. `tools/generate_heston_hw_fixture.py`
regenerates the QuantLib CSV; tests need neither Python nor QuantLib.
