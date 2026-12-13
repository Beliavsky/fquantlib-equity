# Lifted Rough Heston

**Targeted QuantLib 1.44 port** of the
[lifted characteristic function](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/analyticroughhestonengine.cpp)
and [fractional-kernel discretization](https://github.com/lballabio/QuantLib/blob/v1.44/ql/math/ode/fractionalkernelapproximation.hpp).
The fractional kernel is approximated by a weighted sum of decaying
exponentials. A finite state per factor replaces the full time-step history.
An exponential predictor-corrector advances the factors, and the existing
Fourier inversion prices plain European calls and puts.

Set `method=rough_heston_lifted` in `rough_heston_price`,
`rough_heston_price_strip`, or `rough_heston_log_cf`.
The optional `factors=` defaults to 20, accepts 1–256, and is independent of
`time_steps=` (512 by default). At H=0.5 the constant kernel is represented
by one factor regardless of the requested count. A strike strip shares the
kernel construction and characteristic-function evaluations across all
its calls and puts. Adams remains the default when no method is selected.

Numerical failure can cause a whole-strip retry with Adams, recorded in
`used_adams_fallback` and `discarded_lifted_evaluations`; set
`adams_fallback=.false.` for a raw comparison. `lifted_factors` is the
number actually used by the final solver, or zero if it was not lifted.
The raw log transform has no fallback. As with Adams, numerically exploding
Fourier-tail transform nodes can be dropped and are counted in the
diagnostics. A finite bounded price is not an accuracy certificate:
refine both the factor count and time grid if accuracy matters.

```text
fpm run --profile release rough_heston_lifted_demo
fpm test --profile release test_rough_heston_lifted
```

## Accuracy and speed on the recorded synthetic panel

Five models (including hard positive/negative correlations, and H=0.5),
six expiries (7–730 days), and fourteen call/put prices per model-expiry
made 420 requests per factor count. Four wing prices near the numerical
floor were rejected by both raw solvers; the table is for the 416
comparable prices per row. Adams used 1,024 steps for the accuracy column;
both solvers used 512 steps for CPU timings. Timings are raw, excluding
fallback, and exclude H=0.5, where only one effective factor is needed.

| Factors | Max gap vs Adams | Within $0.01 | Median speed vs Adams |
|---:|---:|---:|---:|
| 8 | $0.07931 | 312/416 | 4.32× |
| 20 | $0.01953 | 384/416 | 2.54× |
| 40 | $0.00722 | 416/416 | 1.56× |
| 80 | $0.00248 | 416/416 | 0.86× |

At 7–30 days, 20 factors were within $0.00445 on all 206 comparable
contracts. Forty factors brought all 82 comparable prices that Padé
missed by more than a cent within the cent threshold. Matching the
actual QuantLib 1.44 lifted engine at the same settings gave 1,664
comparisons with maximum absolute difference below 8.2e-14 per share.
These are sample errors and timings, not guarantees or market-fit claims.
The fine-time check in the JSON includes differences caused by truncating
the Fourier tail at different nodes.

The benchmark is `benchmarks/rough_heston_lifted_quantlib_1_44.json`.
Build `tools/rough_heston_lift_grid.f90` against the library, then pass its
executable to `python tools/compare_quantlib_rough_heston_lifted.py` with
QuantLib 1.44 installed. The kernel code is attributed in
`licenses/quantlib-rough-heston.txt`.
