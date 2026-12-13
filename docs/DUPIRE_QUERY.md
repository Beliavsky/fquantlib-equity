# Dupire local-volatility queries

This **qf-equity extension** derives local volatility from a smooth European
Black implied **total variance** surface. It does not call the local-volatility
PDE and does not fit a surface to American option prices.

`qf_dupire` exposes four entry points:

- `essvi_local_vol(fit,times,k_lows,k_highs,t,k[,knot_side,short_end_clock])` uses analytic
  derivatives of the existing fitted eSSVI interpolation. Supply strictly
  increasing positive year fractions and the observed lower/upper log-forward
  moneyness bounds for each fitted expiry. Use
  `k=log(strike/forward(t))`, where `forward(t)` is the forward associated with
  the source surface. The valid strike range is the intersection of those for
  the two expiries spanning the derivative. The first and last expiry use
  inward derivatives by default. At an exact **interior** fitted expiry the
  default reports `dupire_time_knot`: pass `knot_side=-1` or `+1` for the
  earlier or later interval. A valid result's `time_side` records that choice.
  No time or strike extrapolation is performed by default. The opt-in
  [short-end rule](ESSVI_SHORT_END.md) extends time only.
- `essvi_wing_local_vol` uses the same fitted smile outside the original strike
  range, up to an explicit limit. See [wing replay](ESSVI_WINGS.md).
- `dupire_from_strike_variance(total_variance,forward,t,strike,t_min,t_max,k_min,k_max)`
  takes two pure, non-elemental procedure arguments: a total variance
  `w(t,strike)` and a forward `F(t)`. It uses central differences within a
  smooth interior interval; give it bounds that exclude any interior knots or
  discontinuities that the stencil must avoid. Time samples use
  `strike * F(t +/- h) / F(t)` so that log-forward moneyness stays fixed.
  Exact endpoints and points with insufficient space for a numerically useful
  central stencil are rejected. No finite difference is taken in calendar
  date units: supply year fractions.
- `dupire_from_derivatives(k,w,wt,wk,wkk)` is pure elemental and works with
  already available derivatives. In particular, `wt` must hold `k` fixed.

For total variance `w` and its derivatives, the local variance is

```text
g = (1 - k*wk/(2*w))**2 - 0.25*(0.25 + 1/w)*wk**2 + 0.5*wkk
local_variance = wt/g
```

A result reports annualized local volatility, local variance, input total
variance, the calendar derivative and the density factor. Check its status
before using any numeric field. Invalid or rejected local volatilities are
not clipped or filled; `g <= 1e-8` and a negative calendar derivative receive
distinct statuses. Exact zero calendar slope with positive density gives
zero local variance. This is a pointwise check, not a global proof that an
entire fitted surface is arbitrage-free. See [Gatheral and Jacquier](https://arxiv.org/abs/1204.0646)
for the density factor and [QuantLib 1.41 LocalVolSurface](https://github.com/lballabio/QuantLib/blob/v1.41/ql/termstructures/volatility/equityfx/localvolsurface.cpp)
for another implementation of the moving-strike time stencil.

Run the standalone synthetic-fitted eSSVI demonstration and tests:

```sh
fpm run --profile release dupire_demo
fpm test --profile release test_dupire
```

The moving-forward test inverts a common-forward, two-lognormal mixture to
obtain implied variance. It compares the queried local volatility to the
exact conditional mixture variance from the component densities. In the
0.75-year slice, the local volatilities at `k=-0.25, 0, 0.25` are about
26.1244%, 22.8150%, and 26.1244%. Incorrectly taking the time derivative at
fixed strike gives about 27.2855%, 22.8150%, and 24.9092%; ATM alone misses
the error. A separate test compares the analytic eSSVI derivatives with
numerical differentiation of the existing eSSVI price-query interpolant.

Completing a PDE coefficient would require modeling the time before the
first fitted expiry and the strike wings. Fixed cash jumps and the response of
an implied smile to a spot scenario are not modeled by the query.
