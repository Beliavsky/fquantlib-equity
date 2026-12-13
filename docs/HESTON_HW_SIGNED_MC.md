# Signed stock–rate correlation in Heston–Hull–White

This European strike-strip pricer is a **qf-equity extension**, not a port
of QuantLib's three-state Monte Carlo engine. Unlike the
[H1-HW approximation](H1_HW.md), it targets the full model and can use either sign
of stock–rate correlation. The variance–rate shock correlation is zero. It
accepts a common expiry and continuously compounded rates/yields, with no
fixed cash dividends or early exercise.

## Try it

```sh
fpm run --profile release heston_hw_mc_demo
fpm test --profile release test_heston_hw_mc
```

The pure `heston_hw_mc_strip` subroutine in `qf_heston_hw_mc` takes vectors
`side`, `strike`, and `rho_sr`, the common spot, time, rates and models, and
explicit path count, step count and seed. The result array has shape
`(size(strike),size(rho_sr))`. Correlations must satisfy
`rho_sr**2 + model%rho**2 <= 1` to roundoff. The first correlation is the
baseline for all paired changes. `standard_error` is the sampling error of
the reported price; `paired_error` is the sampling error of the *change*,
using the same paths. Neither includes time-discretization error. Compare
different step counts separately. Deterministic-variance limits use exact
Black pricing with deterministic integrated covariance, with zero simulated paths.

## Estimator

Under the expiry-forward measure, variance retains its CIR dynamics because
its Brownian shock is independent of the rate shock. Simulate the variance
with the existing Andersen QE-martingale step. After conditioning on each
variance path, the remaining equity and rate shocks are Gaussian and can be
integrated by Black pricing. The conditional forward uses the QE martingale
correction at each step and does not depend on the candidate stock–rate
correlation. In the continuous limit, the conditional log variance is

```text
(1 - rho_sv^2) I + R + 2 eta rho_sr J
I = integral_0^T v(s) ds
R = eta^2 integral_0^T B(T-s)^2 ds
J = integral_0^T B(T-s) sqrt(v(s)) ds
B(h) = (1-exp(-a*h))/a, or h at a=0.
```

The implementation integrates the rate-only variance exactly, uses the
mean bond loading on each step for the cross term, and completes a square
to keep conditional variance nonnegative near the correlation boundary.
It evaluates the out-of-the-money right based on the unconditional forward
and recovers the other right by exact put–call parity. At fixed model and
curves, both rights at a strike therefore have the same pathwise change
when correlation changes.

## Benchmark

Ten years, spot and strike 100, rate 2%, no dividend yield; Heston v0=theta=0.05,
kappa=0.3, vol of vol 0.60, rho_sv=-0.30; Hull–White a=eta=0.01.

| Stock–rate correlation | MC price | MC change (paired SE) | QuantLib FD price | FD change |
| ---: | ---: | ---: | ---: | ---: |
| −0.60 | 29.10916 | −1.46572 (0.00286) | 29.16946 | −1.45684 |
| 0 | 30.57488 | 0 | 30.62630 | 0 |
| +0.60 | 31.93907 | +1.36419 (0.00244) | 31.98350 | +1.35720 |

The absolute Monte Carlo prices have sampling SEs near 0.058. Paired changes
have standard errors about 29–34 times smaller than treating the two prices
as independent. The 256-to-512-step runs differed by at most 0.0059 in the
changes, with 32,768 and 65,536 paths respectively.

The Monte Carlo uses 65,536 paths at 512 steps. The full-model benchmark
uses the [QuantLib 1.41 three-factor finite-difference engine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdhestonhullwhitevanillaengine.cpp),
with finest grid (145 time, 215 spot, 76 variance, 33 rate). The
[CSV](../benchmarks/heston_hw_mc_fd_quantlib_141.csv) includes two coarser
grids and can be regenerated with `tools/generate_heston_hw_mc_fd.py`.
The checks also cover the analytic independent-rate price, a deterministic
changing-variance fixture, exact parity, and reproducibility.
