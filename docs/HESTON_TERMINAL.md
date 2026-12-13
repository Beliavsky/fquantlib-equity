# Heston terminal probabilities and quantiles

**Targeted QuantLib 1.41 port.** Based on
[HestonRNDCalculator](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/utilities/hestonrndcalculator.cpp);
see the [attribution](../licenses/quantlib-heston-terminal.txt).
The port uses the same Fourier inversion in log spot, reusing qf-equity’s
stable Heston characteristic function. It uses paired Gauss–Legendre
panels and a bracketed inverse instead of QuantLib’s exponential
map, Gauss–Lobatto quadrature, and generic inverse solver.

```fortran
use qf_equity, only: dp, qf_ok
use qf_heston, only: heston_parameters, heston_terminal_result, heston_quantile_result, &
    heston_terminal_law, heston_terminal_quantile
type(heston_parameters) :: model
type(heston_terminal_result) :: law
type(heston_quantile_result) :: q
model = heston_parameters(.03_dp, 1.4_dp, .055_dp, .72_dp, -.65_dp)
law = heston_terminal_law(log(95._dp), 103._dp, .75_dp, model)
q = heston_terminal_quantile(.01_dp, 103._dp, .75_dp, model)
! Check status == qf_ok before using results.
```

Both procedures are pure elemental. Supply a positive forward
`F = S0 * yield_discount / rate_discount` for the given maturity,
measured in years. The law assumes constant Heston parameters,
deterministic carry, and no cash dividends or jumps. The result
is an option pricing probability, not a real-world forecast.

- `law%cdf` is the right-continuous probability of a terminal spot at or below
  the supplied cutoff. For a continuous distribution this is also the
  strict-below probability.
- `law%log_density` is density with respect to log spot, matching the
  QuantLib convention. `law%spot_density` divides it by the cutoff spot.
- `q%log_spot` and `q%spot` return the quantile in either unit for
  `0 < probability < 1`.
- Zero vol-of-vol with positive integrated variance takes the analytic
  lognormal limit. When the law is a point mass (including zero maturity),
  `atom=.true.`, the quantile is the forward and both density fields are NaN.
  At zero maturity supply current spot as the forward. Use a strict comparison
  with that forward to compute a strict-tail probability in the atom case.
- Default absolute probability tolerance is `1e-9`; optional
  `tolerance` accepts `1e-13` through `1e-4`. Log-density tolerance is
  scaled by the inverse expected volatility over the horizon when larger than
  one. The reported error fields are numerical estimates, not rigorous bounds.
  Quantile error is in probability units; it is not an error bound on the spot
  quantile. Very deep tails and nearly singular models can return
  `qf_no_convergence` instead of an unreliable number.

## Command line

```text
fpm run --profile release heston_terminal -- fixtures/heston_terminal_panel.txt
```

First input line: number of queries. Then one whitespace-separated row
per query: `MODE QUERY FORWARD YEARS V0 KAPPA THETA VOL_OF_VOL RHO`.
Mode 0 takes **spot** as the cutoff and prints CDF and both densities.
Mode 1 takes a probability and prints both units of its quantile.
Status is per row, and a nonzero exit code indicates a failed row.

In the bundled synthetic example, the probability of finishing below 95
is **23.08%**. The 1%, 50%, and 99% spot quantiles are **50.60**, **105.84**,
and **135.71**. With three synthetic put bid–ask quotes from this law, the
independent quote-only LP bounds that probability at **21.26–24.93%**.
A modeled probability falling inside a quote-only interval does not itself
establish that all the model’s prices lie inside their bid–ask quotes.

## Verification

The native tests include an independent Riccati-ODE/Fourier fixture, strike
derivatives of European prices, the log/spot density Jacobian, analytic
limits, and the three-quote comparison.
`tools/check_heston_terminal.py PATH_TO_HESTON_TERMINAL` regenerates the
independent ODE/Fourier reference with SciPy and checks 42 CDF/density pairs
and 42 quantiles against QuantLib 1.41. These Python packages are for
verification only; neither is a dependency of the Fortran tool.
