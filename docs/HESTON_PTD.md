# Piecewise time-dependent Heston European pricing

This is a **targeted QuantLib 1.41 port** of the backward affine
characteristic-function recursion and Lewis/Andersen–Piterbarg
control-variate integrand in `AnalyticPTDHestonEngine`. It uses native
shared Fortran quadrature rather than QuantLib's integration framework.

```text
fpm run --profile release heston_ptd_demo
fpm test --profile release test_heston_ptd
```

Module `qf_heston_ptd` provides the pure
`heston_ptd_price(side, s, k, t, r, q, v0, ends, buckets, tolerance)` and
`heston_ptd_price_strip(side, s, k, t, r, q, v0, ends, buckets, tolerance)`.
Use scalar right and strike for the former and equal-length arrays for
the latter. Strike strips may mix calls and puts at one expiry. Only
one characteristic-function evaluation is done per quadrature node for
the whole strip.

`ends` contains strictly increasing positive interval endpoints in
years from valuation. Each `heston_ptd_bucket(kappa, theta, sigma, rho)`
contains mean reversion, long-run variance, vol of vol, and equity–variance
correlation. The first bucket starts at time zero. Variance is carried
through the parameter boundaries; it is not reset to a new initial value.
Expiry may lie within a bucket or at a knot. There is no extrapolation
past the final endpoint. Rates and continuous dividend yield are flat
and continuously compounded. This release is European only and has no
cash-dividend schedule, Greeks, or calibration routine.

The result has `price`, `estimated_error`, `status` and `evaluations`.
Check `status`; `qf_no_convergence` means the finite integration,
quadrature comparison, or tail check did not meet its target. Error
estimates use a quadrature-pair discrepancy and tail heuristic, not a
rigorous error bound. The optional `tolerance` is a normalized integrand
target, default 1e-10, allowed 1e-13 to 1e-5. The active bucket/expiry
range is capped at 128 buckets and 30 years, with
`abs(log(forward/strike)) <= 12`. Extremely short or low-variance
stochastic cases can reach the quadrature limit; a deterministic
variance schedule uses exact integrated variance and Black prices
instead. A zero-vol-of-vol bucket inside an otherwise stochastic
schedule uses the linear affine update. These zero-vol-of-vol branches
and shared strips are qf-equity extensions.

The 280 checked-in QuantLib prices cover both rights, one through
three effective regimes, and expiries immediately before, on and after
a parameter boundary. Independent RK4 integration of the Riccati
equations confirms that reversing two equal-length buckets changes the
ATM call from 9.32466208 to 9.96401204 despite identical average
parameters. Identical buckets reduce to the existing constant Heston
engine. Knot-expiry prices are independent of all later buckets.

Optional reproduction (not needed to build or test Fortran):
`python tools/generate_heston_ptd_fixture.py` with QuantLib 1.41 and
`python tools/check_heston_ptd_riccati.py` with NumPy/SciPy.
