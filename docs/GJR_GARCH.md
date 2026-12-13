# European GJR-GARCH(1,1)

This is a **targeted QuantLib 1.41 port** of
[`AnalyticGJRGARCHEngine`](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/analyticgjrgarchengine.cpp),
with a native strike-strip interface. It is a fast Edgeworth approximation,
not an exact distribution. Only European calls and puts are supported.
For a numerical fallback see [discrete Monte Carlo](GJR_GARCH_MC.md).

```sh
fpm run --profile release gjr_garch_vanilla -- fixtures/gjr_garch_strip.txt
```

The first input line is `N STEPS SPOT DISCOUNT YIELD_DISCOUNT`. The second is
`INITIAL_VARIANCE OMEGA ALPHA BETA GAMMA LAMBDA`. Then enter one `C strike`
or `P strike` per line. The `qf_gjr_garch` module exposes the pure elemental
`gjr_garch_european` and `gjr_garch_log_moments` and pure `gjr_garch_strip`.
The strip computes the moments once, in O(STEPS²) time and O(STEPS) memory;
QuantLib's inner third-lag summation is replaced by prefix sums. The moments
exclude carry.

## Conventions

Let `z` be standard normal, `x = z - lambda`, and `h` the current step's
variance. Each step adds `carry - h/2 + sqrt(h)*z` to log spot, and updates
`h = omega + (beta + (alpha + gamma*I[x<0])*x**2)*h` for the next step.
All variance inputs are **per step**, not annualized. For daily steps, pass
the actual integer number of model steps, not a year fraction or a
calendar-day count unless that's the model's convention. The two expiry
discount factors determine total carry. No rate or yield curve is needed
inside the interval for this European payoff. No cash dividend events,
calibration, Greeks, or early exercise are included.

For a nonzero dividend yield, the returned cash PV is the corresponding
QuantLib 1.41 result multiplied by the dividend discount factor
(when the QuantLib model's rounded period count equals its unrounded one).
This gives ordinary equity put-call parity, `call - put = spot*YIELD_DISCOUNT
- strike*DISCOUNT`. The zero-step, one-step and deterministic variance cases
are handled exactly (intrinsic/Black); they don't need an Edgeworth correction.
Supply positive finite spot, strike and discount factors. The implementation
supports 0 to 2,520 steps; coefficients must keep the conditional variance
nonnegative. The implementation rejects extreme parameter scales and
reports nonconvergence for moments outside its numerical range.

A successful approximation can still violate no-arbitrage bounds. The
result's `violates_bounds` flag checks the individual option bounds
within roundoff, not strip monotonicity or convexity. Raw approximations
are never silently clipped. In-range prices can still have material error.

## Independent checks

```sh
python tools/check_gjr_garch.py PATH_TO_GJR_GARCH_VANILLA
```

The script needs QuantLib Python 1.41, NumPy and SciPy; the native package does
not. The 630 QuantLib comparisons cover both sides, nonzero and zero dividend
yield, and positive and negative carry and leverage settings. The Monte Carlo
check simulates the **discrete recursion** directly rather than the QuantLib
engine's continuous diffusion approximation. It uses 262,144 antithetic pairs
per case with the last shock integrated analytically; the printed standard
errors are for paired observations, not individual paths.

With spot 100, in the more asymmetric parameter case a 63-step 105 call
priced at 2.17257 vs 2.26588 (MC SE 0.00587), and a 21-step 120 call priced
at 0.04238 vs 0.02488 (MC SE 0.00060). The 5-step 80 put returned a negative
raw price (-0.00001862) and was flagged. These examples are stress checks,
not an accuracy guarantee for other parameters.
