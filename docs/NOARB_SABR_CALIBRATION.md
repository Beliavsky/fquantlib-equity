# Fixed-beta no-arbitrage SABR calibration

Targeted Fortran adaptation of QuantLib 1.44's
[NoArbSabrInterpolation](https://github.com/lballabio/QuantLib/blob/v1.44/ql/experimental/volatility/noarbsabrinterpolation.hpp)
and [XABR weighting](https://github.com/lballabio/QuantLib/blob/v1.44/ql/math/interpolations/xabrinterpolation.hpp).
The Fortran search uses bounded, multistart damped least squares in initial
relative volatility, vol-of-vol and correlation, with beta supplied. This is
a single-expiry fit to Black IVs, not a surface fit or a price-space fit.

```sh
fpm run --profile release noarb_sabr_calibrate -- fixtures/noarb_sabr_calibration.txt
```

The panel starts with `N_TRAIN N_QUERY FORWARD YEARS DISCOUNT BETA VEGA_WEIGHT`,
followed by sorted, distinct `STRIKE BLACK_IV` observations and then
`SIDE STRIKE` queries (put = −1, call = +1). Supply at least three training
quotes; `VEGA_WEIGHT` is 1 to use Black vega at the input IV or 0 for equal
weights. The optional second command-line argument is a different path for the
absorption table. The CSV prints status, rank, bound flag, alpha, nu, rho,
unweighted RMS, QuantLib-convention weighted RMS and max IV error for each
fit; then direct Doust premiums/IV/status and Hagan premiums/IV. Prices use
the supplied discount factor. Queries do not participate in calibration.

In Fortran, load the existing table once and call pure `fit_noarb_sabr_smile`
from `qf_noarb_sabr_calibration`. It returns `sabr_fit_result`; use the fitted
parameters to construct `make_noarb_sabr_smile` and price a strip. In this fit,
`weighted_rms` is QuantLib's weighted IV error with the sample adjustment
`sqrt(n/(n-1))`; the existing Hagan API's weighted RMS is unchanged, and the
comparison CLI adjusts it for display. The public pure
`noarb_sabr_iv_rms` uses the same objective and reporting convention.

The optimizer minimizes squared IV errors multiplied by normalized *one-power*
Black vega, not squared Black vega. It uses OTM premiums to invert model IVs.
If an evaluation cannot normalize its forward or invert any training IV, the
whole candidate is invalid; it never silently drops quotes or substitutes a
Hagan volatility. Hagan can seed the optimizer but does not price the Doust
fit. The pricing domain and finite-support approximation are described in
[No-arbitrage SABR](NOARB_SABR.md). Fixed beta, no shifts, and lognormal IV
only. The fit reports bounds, an estimated rank and numerical status; it does
not guarantee a global minimum. No-arbitrage within one expiry does not imply
calendar consistency or that far-wing prices are identified by the quotes.

The benchmark uses the same nine training strikes and objective for both
models, then compares **direct premiums** on nine strictly out-of-range
strikes. It also fits QuantLib 1.44 away from the generating parameters and
reconstructs its raw Doust pricer at the fitted parameters; it does not price
using the interpolated smile's IV fallback. See
`benchmarks/noarb_sabr_calibration.json` for inputs, fitted parameters and every
held-out premium. The Python comparator requires QuantLib 1.44 and takes the
native calibration executable, table path and optionally `--fd SABR_VANILLA_EXE`.
Build and run of the Fortran fitter itself require no Python or QuantLib.

## Holdout results

RMSE in premium units per share, not volatility points:

| Synthetic reference | Expiry | Quote weighting | Doust | Hagan |
|---|---:|---|---:|---:|
| Raw QuantLib Doust | 365 days | Vega | 0.000001 | 0.001760 |
| Raw QuantLib Doust, stressed | 730 days | Vega | 0.000006 | 0.423857 |
| Raw QuantLib Doust, perturbed training IVs | 183 days | Vega | 0.000278 | 0.000272 |
| Raw QuantLib Doust, perturbed training IVs | 365 days | Equal | 0.000434 | 0.001401 |
| Hagan | 365 days | Vega | 0.001886 | <0.000001 |
| Refined SABR finite differences, stressed | 730 days | Vega | 0.158346 | 0.219449 |

The finite-difference case uses the same generating parameters as the stressed
Doust case. Its two grids differed by at most 0.001806 across training and
holdout strikes. On this panel Hagan fit the training IVs more closely, while
Doust reduced holdout premium RMSE by 28%; it still underpriced the five
downside wing puts. The fit reached the allowed vol-of-vol bound. At strike
25, the finite-difference put was 2.9706, Doust 2.7448, and Hagan 3.3100.
That is a synthetic extrapolation check, not evidence of a live-market edge.

Native Doust fit wing prices differed from the QuantLib fit's direct prices
by at most 0.000325 per share in the vega-weighted panels. The unweighted
perturbed panel differed by up to 0.00314; the native optimizer reached a
slightly lower in-sample IV objective there. No bitwise optimizer or pricing
equivalence is expected.
