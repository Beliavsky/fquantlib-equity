# Three-factor Heston–Hull–White Bermudan strips

This is a **qf-equity extension**, not a port of a QuantLib Bermudan engine.
It trains exercise policies on the [three-factor paths](HYBRID_HW_PATH.md).
Both puts and calls share the same stock, variance and short-rate paths,
but each strike/right gets its own continuation policy. Stock–rate
correlation can have either sign. Variance–rate correlation is zero.

Use pure `hybrid_hw_bermudan_strip` or its single-option wrapper
`hybrid_hw_bermudan` from `qf_hybrid_hw_bermudan`. Provide a
`hybrid_hw_model`, `exercise_schedule`, training and pricing path counts,
requested time steps and a seed. The model's forward-measure date is
the common expiry. Include only pre-expiry dates in the schedule, with
time zero optional. Expiry is always a decision date. Each interval is
subdivided without moving its decision date; `simulation_steps` reports
the actual count. The engine assumes flat rates and continuous dividend
yield. It does not model fixed cash dividends or continuous American exercise.

## How it prices

The backward regression uses discounted cash flows from in-the-money
training paths and a quadratic basis in spot, signed variance state and
short rate. A rank-revealing check drops numerically dependent columns
(e.g. at deterministic variance), retaining the other state variables.
With too few eligible paths or no fit, the policy waits for the next
decision. The European no-arbitrage intrinsic bound floors the continuation
estimate. Time-zero exercise, when available, is chosen from training
paths only.

A cash flow at time t is weighted by P(0,T)/P(t,T) under the T-forward
measure. That weight is not a pathwise money-market discount. The
independent pricing stream evaluates the first exercise indicated by the
learned policy, or expiry if none. `european` is the expiry-only estimate
on the same pricing paths; `premium` is the paired difference and
`premium_error` its sampling standard error. `standard_error` pertains to
Bermudan price. Neither error includes time discretization or uncertainty
about the exercise policy. The learned policy is feasible but need not
be optimal. A finite-sample premium can be negative and is not clipped.

## Checks

With spot 100, rate 6%, yield 5%, Heston v0=0.04, theta=0.045, kappa=1.3,
vol of vol 0.34 and rho_sv=-0.45, Hull–White a=0.15 and eta=0.035, compare
exercise at 183 days, one year and two-year expiry against QuantLib 1.41's
[three-factor grid](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdhestonhullwhitevanillaengine.cpp).

| Stock–rate rho | Right, strike | Held-out MC | Refined grid | Sampling SE |
| ---: | --- | ---: | ---: | ---: |
| −0.50 | Put 105 | 11.71051 | 11.76858 | 0.03595 |
| −0.50 | Call 90 | 16.26633 | 16.21815 | 0.04205 |
| +0.50 | Put 105 | 12.45097 | 12.51549 | 0.04008 |
| +0.50 | Call 90 | 16.92204 | 16.87945 | 0.05459 |

The maximum absolute gap was 0.06452 per share. The last two grid
resolutions differed by at most 0.00343 per share in these cases.
The full [grid refinement](../benchmarks/hybrid_hw_bermudan_fd_quantlib_141.csv)
is reproducible with `tools/generate_hybrid_hw_bermudan_fd.py`.
The tests also verify that expiry-only schedules return the raw European
strip exactly, a constant-volatility Bermudan put agrees with the exact
Gaussian-transition engine within 0.033 per share, same-seed permutation
and scalar wrappers agree, and immediate exercise can be selected.

```sh
fpm run --profile release hybrid_hw_bermudan_demo
fpm test --profile release test_hybrid_hw_bermudan
```
