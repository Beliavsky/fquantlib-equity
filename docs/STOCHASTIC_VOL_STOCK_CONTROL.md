# Terminal-stock control variate for Bermudan Monte Carlo

This is a **qf-equity extension**, not a new QuantLib port.
Use `--stock-control` with either `heston_bermudan` or
`bates_bermudan`, or pass `stock_control=.true.` to the corresponding
Fortran function. This is opt-in and works with flat or dated curves.
Nonzero fixed cash dividends are not supported with this option, because
the stock can be absorbed at zero and the same mean formula no longer
applies.

```sh
fpm run --profile release --target bates_bermudan -- P 100 100 1 .04 .005 .035 1.8 .045 .35 -.60 .85 -.11 .20 .25 .50 .75 --train=8192 --price=65536 --steps=32 --seed=23 --stock-control
```

For each pricing path, let Y be its discounted payoff under the learned
exercise policy and X be its discounted **terminal** stock, even if the
option exercised early. The pricer averages
`Y - beta * (X - E[X])`. Without cash dividends, the Heston martingale
correction and Bates jump compensation give
`E[X] = spot * exp(-integral(q dt))` on the same simulation grid.
No continuous-time option price is substituted for a finite-step mean.

The coefficient beta is fitted on the training panel, separately from
the held-out pricing paths. Enabling the control does not alter the
exercise policy, seed streams, or positive payoff count. The controlled
standard error is computed on the adjusted held-out samples; the same
CSV also reports `raw_price`, `raw_standard_error`, `stock_beta`,
and `stock_control_used`. Output without the flag is unchanged.
The Fortran result exposes the corresponding fields when
`stock_control_used` is true. If there are no early exercise dates,
immediate exercise is chosen, the flat no-jump constant-variance
shortcut applies, or the fitted coefficient is zero or unresolvable,
the original estimate is returned with the control marked unused.

The error bar remains conditional on the fitted policy and does not
include policy or diffusion-time error. The controlled estimator is not
clipped at zero; clipping would change its mean. Noise reductions vary
by contract, and a noisy training estimate can increase variance.
Compare the reported raw and controlled standard errors before relying
on a particular improvement.

The native test checks a nearly linear terminal payoff whose sampling
error collapses to roundoff, including independent dated rate and yield
integrals. It also checks that varying the training sample changes the
coefficient without changing held-out draws for a fixed exercise policy.
The benchmark script reports median wall time at the same path counts.

## Same-path benchmark

GNU Fortran release build on Linux, seed 23, 8,192 training and
65,536 pricing paths, 32 requested steps, three exercise dates.
Times are median child CPU seconds from nine alternating runs per
configuration pinned to one CPU. Timing was noisy; these comparisons
do not establish portable overhead.

| Model and right | Raw SE | Controlled SE | SE reduction | Raw CPU s | Controlled CPU s |
|---|---:|---:|---:|---:|---:|
| Heston put | 0.03655 | 0.02246 | 38.6% | 0.357 | 0.336 |
| Heston call | 0.02807 | 0.01941 | 30.8% | 0.370 | 0.403 |
| Bates put | 0.05202 | 0.03174 | 39.0% | 0.440 | 0.521 |
| Bates call | 0.04588 | 0.03029 | 34.0% | 0.611 | 0.594 |

The product of runtime and estimated variance was smaller by a
factor of 1.9 to 2.8 in these four samples. Without the flag, all four
CLI outputs were identical to v0.72.0.

```sh
python tools/benchmark_sv_mc_stock_control.py path/to/heston_bermudan path/to/bates_bermudan --repeats 9
```
