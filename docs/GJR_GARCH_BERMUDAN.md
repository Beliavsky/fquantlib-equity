# One-date Bermudan GJR-GARCH

This **qf-equity extension** prices European and Bermudan calls and puts
under the [discrete GJR-GARCH model](GJR_GARCH_MC.md). It supports a strip with
one common scheduled exercise date before final expiry. It is not a QuantLib
port and does not price arbitrary multi-date exercise schedules yet.

```sh
fpm run --profile release gjr_garch_bermudan -- fixtures/gjr_garch_bermudan.txt
```

The first line is `N STEPS EXERCISE_STEP SPOT DF YIELD_DF PAIRS SEED TRAINING_PAIRS`.
The second is `INITIAL_VARIANCE OMEGA ALPHA BETA GAMMA LAMBDA`.
Each following line is `C strike` or `P strike`. An exercise step equal to
`STEPS` gives the European contract. For positive expiries, exercise at time
zero is not supported. Exercise after step j uses the updated spot and the
variance that will apply to the next return. Two expiry factors imply flat
per-step discount and dividend yield; no cash dividend events.

The pure Fortran function `qf_gjr_garch_mc:gjr_garch_bermudan_strip` returns
the policy price, a same-path European reference, a paired early-exercise
premium and its standard error, an exercise fraction, and a continuation fit
rank (when applicable). If only one step remains, continuation is exact
conditional Black. It is also exact conditional Black for deterministic
variance, using the sum of remaining step variances. The expectation up to
the decision is still evaluated by Monte Carlo.

Otherwise the continuation estimate is a quadratic in spot and current
variance, including their cross term, fitted to in-the-money training paths.
Pricing uses an independent RNG stream and freezes that policy. The final
Gaussian return is integrated analytically in the training and evaluation
payoffs. A rank-zero fit never exercises; the no-dividend call with
nonnegative rates also never exercises. The fitted price estimates the value
of one feasible policy, not necessarily the optimal Bermudan value. A weak
policy can underperform never exercising. Signed paired premiums are not
clipped, and their standard errors describe evaluation noise, not policy
bias or the uncertainty from choosing another training sample.

## Independent reference

```sh
python tools/check_gjr_garch_bermudan.py PATH_TO_GJR_GARCH_BERMUDAN
```

The verifier uses SciPy quadrature: six two-step cases with exact continuation
and four three-step cases with an independently integrated optimal decision.
In the two-step stress panel the 92 call has an exact exercise premium
of 0.31727656; the native estimate is 0.31726638. In the three-step panel,
the 108 put's estimated learned-policy premium is 0.27982 (paired standard
error 0.00390) versus an optimal 0.28654. These are synthetic test cases, not
general bounds on the exercise-policy error.
