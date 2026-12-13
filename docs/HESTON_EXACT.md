# Broadie–Kaya Heston simulation

Targeted adaptation of the transition decomposition and continuous conditional
characteristic function in
[QuantLib 1.44 HestonProcess](https://github.com/lballabio/QuantLib/blob/v1.44/ql/processes/hestonprocess.cpp)
and [Broadie and Kaya](https://doi.org/10.1287/opre.1050.0247).
The Fortran implementation uses its own cosine-series CDF inversion rather
than copying QuantLib's Laguerre, Lobatto or trapezoidal quadrature choice. It
is a reference path transition, not the default Heston Monte Carlo engine.

## Use

```sh
fpm run --profile release heston_exact_transition < fixtures/heston_exact_transition.txt
```

Supply one row per transition:
`SPOT VARIANCE YEARS INTEGRATED_CARRY KAPPA THETA SIGMA RHO U_VARIANCE U_INTEGRAL Z_SPOT`.
Integrated carry is the deterministic rate integral minus the dividend-yield
integral over the step, not a rate. The two uniforms and one standard normal
must be independent. The output is terminal spot, terminal variance,
integrated variance, number of cosine coefficients and status. The native
`qf_heston_exact` Fortran module provides pure elemental `heston_exact_step`,
`heston_exact_variance` and `heston_bridge_cf`; the latter is the characteristic
function of the **integral**, not the average. A caller can reuse
`prepare_heston_exact_bridge` for a fixed pair of variance endpoints.

1. Invert the exact scaled noncentral chi-square CIR endpoint law.
   The log-coordinate inversion retains tiny positive draws even for low
   Feller ratios; it does not give the variance an artificial atom at zero.
2. Invert the law of the integrated variance conditional on both endpoints,
   using the continuous-branch transform, a mode-scaled Bessel power series,
   a moment-generating-function upper-tail bound, and a cosine expansion.
3. Draw the conditional lognormal stock using the integrated variance and the
   variance Brownian integral inferred from the endpoint identity.

“Exact” means no Euler/QE time discretization in a supported transition. The
CDF and inverse transforms are numerical; the Fourier-series stopping
criterion is not a certified uniform error bound. The integrated-variance
uniform is restricted to [1e-8, 1−1e-8]. Positive stochastic CIR shape is
required; exceptionally small times, extreme shape/noncentrality, or a series
that fails the 32,768-term budget return a failure status. Do not clip a
caller-supplied uniform or discard an unresolved draw and then treat the
remaining paths as an exact sample. The zero-vol-of-vol case is evaluated
analytically. This implementation does not provide continuous barrier
monitoring, stochastic rates, cash dividends, or continuous early exercise.

## Validation and bias benchmark

The SciPy oracle uses a separate noncentral chi-square implementation and
independent sine-integral CDF quadrature. Across 18 transitions its largest
conditional CDF residual at a native quantile was 2.12e-10. Four median
transitions also compare against upstream QuantLib Lobatto. Its looser
numerical inversion is a secondary comparison, not a machine-precision
contract. A separate real CIR-density ratio fixture tests four conditional
Laplace moments; integrating the native quantiles with 512 midpoints gives a
maximum discrepancy of 2.34e-5, including midpoint quadrature error.

For one-year, low-Feller stress use spot 100, rates 3%, yield 1%, initial and
long-run variance .04, mean reversion .5, vol-of-vol .7 and rho −.8. The
Broadie–Kaya estimates integrate out the last stock Gaussian and report
standard errors across eight independent scrambled Sobol replicates, 512
variance pairs each. QE-M uses 524,288 paths per estimate; errors in the
table are not paired errors.

| Option | Native Fourier | Broadie–Kaya (SE) | QE-M 1 step | QE-M 4 steps | QE-M 16 steps |
|---|---:|---:|---:|---:|---:|
| 100 call | 6.87912 | 6.87907 (.00035) | 6.86593 | 6.85338 | 6.86973 |
| 115 call | 0.64891 | 0.64894 (.00013) | 0.94319 | 0.66277 | 0.64876 |
| 90 put | 2.96588 | 2.96818 (.00370) | 2.84057 | 2.96256 | 2.95691 |

The 115 call's one-step QE-M overprice was 29.4 cents versus a QE sampling
SE of 0.41 cents. At 16 steps the gap was smaller than sampling noise. The
ATM one-step difference does not establish bias. This single synthetic
stress is not a general step-count prescription. Transition cost is high
here (median 10,480 cosine terms), so exact simulation remains a reference.

```sh
python tools/check_heston_exact.py PATH_TO_HESTON_EXACT_TRANSITION \
  --qe PATH_TO_HESTON_MC_VANILLA --fourier PATH_TO_HESTON_EUROPEAN --output check.json
```

Use the actual executable paths from FPM. The benchmark needs Python,
QuantLib 1.44, NumPy and SciPy, but the Fortran executable does not.
The full recorded result is in `benchmarks/heston_exact.json`.
