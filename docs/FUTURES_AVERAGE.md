# European arithmetic average-price futures options

A **targeted QuantLib 1.44 port** of the arithmetic average-price payoff
and Monte Carlo approach in
[MCDiscreteArithmeticAPEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/asian/mc_discr_arith_av_price.hpp).
See the [QuantLib notice](../licenses/quantlib-arithmetic-average.txt).
The native interface specializes the process to a single lognormal futures
contract, uses Philox rather than QuantLib's random generator, and shares all
draws across strikes. It is not a port of the C++ interface or a full WTI
monthly-roll engine.

## Inputs and convention

- Supply today's futures price, annualized volatility, futures maturity,
  option expiry, and the discount factor in `futures_option_market`.
  European premium-style settlement discounts the payoff; the idealized
  daily-margin convention uses a discount of one.
- Supply the count and arithmetic sum of known fixings. Future fixing days
  must be strictly increasing and no later than option expiry. Valuation,
  expiry, maturity and fixing days are Gregorian ordinals; the volatility
  clock is Actual/365F. If today is in the list, today's supplied futures
  price is used as that fixing. If today's actual settlement is already in
  the known sum, omit today from the schedule. The caller supplies the dates;
  no holiday, exchange calendar or automatic contract roll is inferred.
- All *future* fixings in this release refer to the same positive futures
  quote and are modeled as a martingale with exact lognormal transitions
  between fixings. Known fixings may be signed. This model does not simulate
  a futures price crossing zero.
- Supply a strip of signed option sides (+1 call, −1 put) and strikes and a
  positive seed. Price and standard error are per futures price unit.
  Each sample is an independent *pair* of antithetic paths. No extra steps
  between fixings are needed for this model.

The payoff is on the arithmetic mean of known and future fixings, with equal
weights per fixing. The `pure` path-payoff helper takes actual fixing values,
without a synthetic time-zero point. The `pure` strip engine reuses arithmetic
and geometric averages on each path. For geometric control, write the full
average as known contribution plus future mean times its weight. Scale the
strike accordingly; use the geometric mean of **future** fixings as a control
with its own exact lognormal forward and variance. This is the native
seasoned-option adaptation of the upstream control-variate idea. The control
is optional; estimates are not floored to hide sampling noise.

The engine prices the out-of-the-money side and obtains the other side by
analytic put–call parity. Fully fixed averages, zero volatility, one random
fixing and strikes below the support use analytic branches. Contract and
simulation limits include up to 1024 future fixings, 4096 strikes, 2 million
antithetic pairs, and total log standard deviation no greater than eight.
Status 5 signals an ill-conditioned estimate (e.g., no sampled variation in
the quantity being averaged); zero estimated error there is not proof of
accuracy. Standard errors are sampling-error estimates, not model-error
bounds. Shared paths imply correlated errors across the strip.

## Run and verify

```text
fpm run --profile release futures_average < fixtures/futures_average.txt
```

First row: `today expiry delivery margining F discount volatility`.
Second row: `past_count running_sum future_count pairs seed geometric_control n_strikes`
(use Fortran logical T or F). Then give the fixing ordinals on one row if
there are any, followed by one `side strike` row per contract. Output includes
price, standard error, status, and whether the analytic branch was used.

`tools/check_futures_average.py --exe PATH` checks 30 synthetic prices against
an independent QuantLib 1.44 MC run, and 12 of them against SciPy conditional
Gaussian quadrature with two stochastic fixings. The maximum differences
were 1.08 combined standard errors and 1.99 native standard errors respectively.
With identical paths and sample counts the geometric control reduced estimated
standard error by 4.71×–53.43× in these fixtures. QuantLib and SciPy are test
references only, not dependencies of the library or CLI.
