# Calibrating Variance Gamma to European option strips

**qf-equity extension, not a QuantLib port.** Fit one risk-neutral
`vg_parameters(sigma,nu,theta)` across several expiries by weighted
least squares. This is not a fit to historical returns. The initial
implementation uses European calls and puts with known deterministic
rate and continuous-yield discount factors and no fixed cash jumps.

Run the reproducible synthetic example:

```text
fpm run --profile release vg_calibrate -- fixtures/vg_calibration_strip.txt
```

A second panel, `fixtures/vg_calibration_curved.txt`, uses nonflat
maturity factors and nonuniform quote weights. The runner writes one
CSV row per starting point with fitted parameters, training errors,
held-out price errors, rank, and termination status. The shared-vol
Black baseline is fitted to the **same training panel**; its reported
holdout RMSE is unweighted, in price units, like the VG holdout RMSE.
The runner rejects a maturity present in both partitions. It does not
use the holdout to initialize, optimize or choose starts.

## Panel format

Whitespace- or comma-separated numeric records, in order:

1. Number of training slices, number of holdout slices, number of starts.
2. Three lower bounds in order **sigma, nu, theta**.
3. Three upper bounds in that same order.
4. One `sigma nu theta` line per starting point.
5. All training slices, then all holdout slices. For each slice:
   - Header: `number_of_quotes spot years rate_discount yield_discount`.
   - Each quote: `side strike price weight`, where side is `1` for a call
     and `-1` for a put. Use weight `1` for equal weight.

Holdout count can be zero; then holdout metrics are unavailable. Discount
factors may come from dated curves, evaluated at each option expiry.
Use an internally consistent market snapshot, forward and quote basis.
This command does not source, repair, or estimate those inputs.

## API, scope and diagnostics

Pure `fit_vg_prices(slices,start,lower,upper[,max_iterations])` in
`qf_vg_calibration` returns a `vg_fit_result`. A `vg_price_slice`
holds the market and the quote arrays at one maturity.
In the API, unallocated weights mean 1. A weight multiplies the
price residual divided by spot; the loss uses its square.
`normalized_rmse` is the root weighted-mean-square of the
spot-normalized errors; `price_rmse` is unweighted in price units.
A common rescaling of the weights does not change the objective.

The solver uses scaled box coordinates, finite differences of the
existing European strip kernel and damped least squares. It rejects
candidates outside the supported exponential-moment range. Bounds
require strictly positive diffusion and gamma-time parameters
(`sigma,nu >= 1e-6`), with the existing VG pricer's practical limits.
Starts must be inside the box and in the supported pricing domain.
The code reports a local fit, not a certified global optimum.

- `qf_ok` means the local objective converged with a numerically full-rank
  Jacobian and quotes that are not all forward-ATM.
- `qf_ill_conditioned` means the optimizer converged, but rank is low
  or the quotes are all approximately at their forwards. A good fit does
  not imply identified parameters.
- `at_bound` flags a box-limited estimate. `qf_no_convergence` may carry
  the best usable iterate, but is not a successful fit.
- For ATM-only input, `has_dual` and `dual` report a distinct
  share-measure reciprocal model when one is found. The dual is a
  model ambiguity witness and need not satisfy the caller's bounds.

The fitted model can be passed directly to
[`vg_bermudan_price`](VG_BERMUDAN.md). This release does not calibrate
Bermudan options, fit cash-dividend European prices, or use real market
quotes in its included examples.

## Independent benchmark

The examples use a separate Fourier inversion to generate 15 training
quotes around the forward and five quotes at an entirely unseen two-year
expiry. Each of three materially different starts recovered the known
parameters (sigma=0.18, nu=0.22, theta=-0.12) on both panels. The largest
held-out price error was below `1e-8` per share in the Linux check.
The flat panel's shared-vol Black baseline missed the held-out strikes
by $0.2294 RMS per share. These are synthetic recovery results, not a
claim about a market fit.

An ATM-only counterexample is included: a negative-skew parameter set and
its positive-skew dual produce identical forward-ATM prices at every
expiry. Yet the respective prices for the same six-month 110 call
(spot and forward 100) are $1.52878 and $2.02090. Adding more ATM expiries
alone cannot distinguish the pair.

The optional reference generator
`tools/generate_vg_calibration_panel.py` requires SciPy/NumPy and uses
the [Carr–Madan damped Fourier inversion](https://engineering.nyu.edu/sites/default/files/2018-08/CarrMadan2_0.pdf).
Neither the Fortran fit nor the tests require SciPy.
