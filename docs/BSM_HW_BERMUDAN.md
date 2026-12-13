# Bermudan equity options under Hull–White rates

This is a **qf-equity extension**, not a QuantLib port. The
[analytic European engine](BSM_HULL_WHITE.md) is the control price and
the expiry-only limit.

```text
fpm run --profile release bsm_hw_bermudan_demo
fpm test --profile release test_bsm_hw_bermudan
```

Use `qf_bsm_hw_bermudan`. Call
`bsm_hw_bermudan(side,s,k,t,r,q,model,exercise,training_paths,pricing_paths,seed)`
for a single contract, or `bsm_hw_bermudan_strip` with arrays of rights
and strikes for a common expiry. The model is `bsm_hw_parameters`;
build the exercise schedule with `qf_exercise::make_exercise_schedule`.
Include only decisions strictly before expiry, which is always included.
The optional valuation-date decision is represented by a zero in the
schedule. A seed is a nonnegative 32-bit value passed as `integer(int64)`.
The routines are pure. Paths are shared across options in a strip.

The transition jointly samples the short-rate factor, its time integral,
and the correlated equity increment exactly between exercise dates. No
Euler timestep is used. Discounting is path-specific. The next-decision
continuation depends on both stock price and the short-rate state.
On the last decision date the expiry-only continuation is analytic; for
earlier dates a two-state regression estimates the remaining premium.
Training and pricing use separate random streams, including for the
optional valuation-date decision. One strictly positive decision date
needs no training if immediate exercise at valuation is unavailable.
An empty schedule returns the analytic European price without simulation.

The estimator adds the exact European price to the mean discounted
difference between early exercise payoff and the conditional European
value at the chosen exercise date. Its `standard_error` measures
held-out pricing sampling error for the fitted policy; it does **not**
include exercise-policy approximation or training error. A fitted
multi-date policy need not be optimal. Results include `price`,
`european`, `standard_error`, `early_fraction`, `status`, and
`pricing_paths` (zero when there is no simulation).

`bsm_hw_conditional_european` accepts the unshifted observed short
rate at the decision date, not the centered Gaussian factor.
For a put with strike 110, spot 85, three years remaining and the
example parameters, its continuation is 31.77 at a short rate of 0%
but 14.97 at 10%. Immediate exercise is 25 in both cases.

The first implementation uses flat input rates and continuous dividend
yield, constant parameters, maturities up to 30 years and at most 256
exercise dates and options. It bounds total path work and supports at
least 32 training paths for multi-date or valuation-date decisions
with at least one later date. It does not support fixed cash
dividends, dated curves or continuous American exercise.

Eight one-decision prices are checked against independent Gaussian
quadrature integrating the continuation decision; the fixture can be
regenerated with SciPy using
`python tools/generate_bsm_hw_bermudan_fixture.py`. No Python dependency
is needed for the Fortran build.
