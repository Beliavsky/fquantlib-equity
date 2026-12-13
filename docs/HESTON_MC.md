# Heston Monte Carlo for European equity options
For scheduled exercise see [Heston Bermudan Monte Carlo](HESTON_BERMUDAN_MC.md).

See [dated Monte Carlo curves](STOCHASTIC_VOL_MC_CURVES.md) for nonflat rate and yield inputs.
The path kernel is a **targeted QuantLib port** of the
[Andersen quadratic-exponential martingale (QE-M) step in QuantLib 1.41](https://github.com/lballabio/QuantLib/blob/v1.41/ql/processes/hestonprocess.cpp#L418).
See [the third-party notice](../licenses/quantlib-heston-mc.txt).
The random stream, simulation driver, numerical guards and diagnostics
are qf-equity code. The production engine needs only Fortran.

```sh
fpm run --profile release --target heston_mc_vanilla -- C 100 100 .5 .03 .012 .032 1.4 .045 .55 -.72 --steps=64 --paths=131072
```

Positional arguments are side (C/P), spot, strike, expiry in years,
continuously compounded rate and dividend yield, then v0, kappa, theta,
vol-of-vol and spot/variance correlation. Both v0 and theta are
**variances**, not volatilities. Defaults: 65,536 paths, 64 equal time
steps and seed 42. Prices are per share.

Fortran users can call `qf_heston_mc:heston_european_mc` with scalar market
arguments, `qf_heston:heston_parameters`, and optional path count, step count
and seed. The underlying pure elemental `heston_qe_step` accepts the current
spot and variance, time step, flat carry inputs, model and two independent
standard normals; its spot normal is the residual driver and its variance
normal determines the new variance. Do not correlate the two draws before
calling it. The QE step puts correlation into spot through the variance path.
The step reports whether the quadratic-normal, exponential-tail, zero-atom,
or deterministic branch was used. A failed martingale moment guard returns
`qf_no_convergence`; use a finer grid rather than discarding failed paths.

The pricer reports a price, Monte Carlo standard error and nominal 95% interval
for the **chosen time grid**, not for exact continuous-time Heston. It also
reports terminal spot divided by the forward (mean should be 1), variance
mean and sample variance, the mixed spot–variance moment, branch counts
and positive payoff count. No positive payoff draws can give a zero error
bar even when the true option value is positive. The exponential-step
count includes zero atoms. At expiry and in the deterministic-variance
limit the pricer returns the exact Black value, zero sampling error and
zero simulated paths. The existing analytic Heston engine remains the
preferred vanilla pricer; Monte Carlo provides the path kernel for later
work on exercise and path dependence.

This European entry point accepts flat inputs or dated deterministic
curves. It does not use fixed cash dividends, early exercise, or Bates jumps. The stock and strike bounds are
`[1e-12,1e12]`, years in `[0,100]` and non-correlation model inputs
in `[0,100]`; each flat cumulative carry input is limited to 30 in absolute
value. Bounds are numerical safeguards, not a suitability recommendation.
The stochastic run permits up to 2 million paths, 16,384 steps and
80 million total steps. The branch-count diagnostics expose how often
each simulated variance mechanism is used.

## Verification

`test_heston_mc` checks the three one-step references (quadratic, zero atom
and exponential tail), expiry, the deterministic limit, invalid inputs,
the martingale moment guard, repeatability, and terminal moments. The
mixed moment checks the covariance wiring independently of the marginals:
if `Y = S_T/F_T`, then `dE[Y V]/dt = kappa*theta -
(kappa-rho*vol_of_vol)*E[Y V]` with initial value `v0`.
It also compares native coarse and fine simulations with analytic Heston.

`tools/compare_quantlib_heston_mc.py` verifies the native step-test fixtures
via QuantLib's actual QE-M process, checks four European prices against
QuantLib's analytic engine, and uses an independent conditional Monte
Carlo calculation with coupled variance normals to estimate time-grid
movement and its **paired** standard error. Python, NumPy, SciPy, and
QuantLib are needed only for this external verification.

With 262,144 paths and 96 steps per run, the largest absolute difference
across the four QuantLib analytic price comparisons was 0.023752 per share
(1.04 Monte Carlo standard errors); the other gaps were smaller than one
standard error each. For the short, high-vol-of-vol call, the paired
conditional comparison found a 32-minus-1-step price movement of
-0.007102 (paired SE 0.000658) and a 32-minus-4-step movement of +0.009529
(paired SE 0.000366). Refinement need not be monotone.
