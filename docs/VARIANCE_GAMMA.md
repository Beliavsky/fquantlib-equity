# Variance Gamma European pricing

The conditional Black formula is a **targeted QuantLib 1.41 port** from
`VarianceGammaEngine`. The strip implementation, log-clock integration,
and explicit martingale-domain and numerical-range checks are
qf-equity extensions, not copies of QuantLib's quadrature.

```text
fpm run --profile release variance_gamma_demo
fpm test --profile release test_variance_gamma
```

Use `qf_variance_gamma`:

- `variance_gamma_price(side,s,k,t,r,q,model,tolerance)` prices a single
  European vanilla option.
- `variance_gamma_strip(side,s,k,t,r,q,model,tolerance)` takes arrays of
  rights and strikes at one expiry and shares the quadrature nodes.
- `vg_parameters(sigma,nu,theta)` specifies Brownian volatility per
  gamma-clock unit, the clock variance rate, and log-return drift per
  clock unit. Positive and negative `theta` allow different skew.
- The result contains `price`, `estimated_error`, `status` and
  `evaluations`. Check the status before using a result. The error
  estimate combines a quadrature-pair discrepancy and a bounded
  truncation tail. `tolerance` is normalized by discounted
  `max(forward,strike)`, default 1e-10.

The terminal log return uses a Brownian component with drift evaluated
at a gamma clock of shape `t/nu` and scale `nu`. The stock martingale
correction requires `d=1-nu*(theta+sigma**2/2)>0`. Integration uses a
log-clock variable and both ordinary and stock-tilted gamma densities.
This removes the zero-clock singularity and gives a tail truncation
check in both measures. The engine integrates the out-of-the-money
side and then applies parity for the in-the-money side. At `nu=0`,
pricing reduces to Black–Scholes with the requested volatility. A
nonzero `theta` with `sigma=0` is a signed gamma model, not a
deterministic limit.

Scope: flat continuous rates and yield, European exercise only, no
fixed cash dividends, calibration, or Greeks. The first numerical
range covers `d>=0.02`, gamma shape `1e-6 <= t/nu <= 1e8` and
`abs(log(forward/strike)) <= 12`. A model with no finite martingale
moment is rejected. A valid VG model too close to the moment boundary
or outside the clock-shape range returns `qf_no_convergence`; it does
not silently use Black–Scholes.

The tests use 120 QuantLib 1.41 reference prices and 70 independent
difference-of-gammas prices, including one-day maturity, signed-gamma
limits, both skew signs, and a small clock variance case. They also
check mixed strip ordering, parity, expiry, and the exact Black limit.
Optional fixture regeneration:
`python tools/generate_variance_gamma_fixtures.py` with QuantLib 1.41
and SciPy; neither is needed to build or run the Fortran code.

The [Bermudan extension](VG_BERMUDAN.md) rolls back early-exercise
premiums on supplied dates for the same process. It is not a QuantLib port.

[European VG calibration](VG_CALIBRATION.md) estimates one risk-neutral
parameter set from European strike strips across expiries.
