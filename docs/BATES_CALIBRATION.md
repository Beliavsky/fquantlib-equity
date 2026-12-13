# Bates calibration and short-expiry holdouts

This **qf-equity extension** adds calibration to the QuantLib-derived
[Bates pricing core](BATES.md). The optimizer is not a QuantLib
translation.

`qf_bates_calibration:fit_bates_prices(slices,start,lower,upper,
jump_start,jump_lower,jump_upper[,max_iterations,fast_quadrature])`
is pure. The first four inputs match the
[Heston fitter](HESTON_CALIBRATION.md). The three additional inputs are
`bates_jumps` values giving the starting point and box bounds for
`intensity,log_mean,log_stddev`. It fits all eight parameters to one
multi-expiry panel using bounded, damped Gauss–Newton, with the same
normalized weighted price residuals as the Heston fitter. The
`bates_fit_result` contains `fit` (model, status, training error,
rank and work counts) and `jumps` (estimated jump parameters).
The fast quadrature flag uses paired Laguerre rules with adaptive
fallback; the ordinary default remains adaptive.

The API fits from one start and does not select a model. At zero
intensity the jump-size parameters have no effect and local Jacobian
rank must drop. A small residual or a full numerical rank does not
establish statistical identification. Compare starts and held-out error,
and treat box hits or nonconvergence as limits on the interpretation.

## Paired experiment

The comparison runner tries two Heston starts and three Bates starts,
with up to 24 and 32 accepted steps per market start, respectively.
It selects the lowest training RMSE among available fits, retaining
status and rank and never using held-out prices. If the best Bates
attempt fails to improve normalized training RMSE by more than
`2e-10` (a numerical threshold, **not** a significance test), the
runner selects the nested no-jump Heston prices. It still reports the
unrestricted Bates attempt separately. eSSVI is the interpolation
benchmark. It is not a nested dynamics model.

The synthetic panel uses QuantLib 1.41 prices with known carry, six
maturities from 14 to 630 days, 54 training and 48 held-out strikes
per model. The short group is at most 35 calendar days. Synthetic
Heston and Bates fits are given up to 100 steps per start. All Bates held-out prices
use the adaptive rule, and the runner independently re-evaluates the
selected nonnested fit on the training strips with adaptive
quadrature to detect material fast-path error.

The market pilot uses the six pre-existing development dates and
both interleaved strike splits from the
[SPXW holdout study](SPXW_HESTON_ESSVI.md), with 25 target training
strike pairs per expiry. Both rights are withheld together before
parity or repair. All three methods receive the same training-only
forwards, discounts and repaired targets. The scored leg is set by
the 19-strike training-only forward, and errors are computed only
on common priced rows. Fit availability and optimizer status are
reported separately. The pilot is not an independent validation
sample, a time-series forecast, or a trading result.

## Synthetic results

- On the Heston-generated quotes, the unrestricted jump fit put intensity
  below `5e-12` per year and was rank-deficient. The nested selection
  chose Heston; both then scored the same held-out prices.
- On the Bates-generated quotes, the calibrated jump inputs recovered
  `(0.8, -0.14, 0.23)`. Short-expiry held-out RMSE was
  `1.41e-12` for Bates, `0.10469` for Heston and `0.08031` for
  eSSVI. The best Heston fit reached a parameter bound. This is a
  clean recovery test, not a statistical test for jumps in noisy data.

See the [synthetic fit output](bates_calibration_synthetic_results.json).

## SPXW pilot results

All three methods priced every target: 216 held-out pairs per split,
72 of them at 35 days or less. RMSE is in index points, scored on a
fixed leg picked from the training-only forward.

| Split | Maturity | Heston | Bates | eSSVI |
| --- | --- | ---: | ---: | ---: |
| Primary | At most 35 days | 2.602 | 2.020 | 0.342 |
| Alternate | At most 35 days | 2.610 | 2.085 | 0.406 |
| Primary | All | 1.966 | 1.555 | 0.347 |
| Alternate | All | 1.961 | 1.587 | 0.372 |

Bates reduced short-expiry midpoint RMSE by about 20–22% versus
Heston, but hardly changed the number of short scored-leg spread
misses: 70 to 68 and 69 to 67, versus 42 and 39 for eSSVI. Bates beat
Heston on five of the six short-expiry date panels in each split, and
did not beat eSSVI on any. Only
3 of 12 unrestricted Bates panels declared convergence at the
initial iteration budget. The same ordering held on those jointly
converged rows, but that is a small, selected subset. The largest
fast/adaptive difference on selected Bates training prices was
below `3.4e-11` index points. These results support adding Bates
as a dynamics model, not replacing eSSVI for market interpolation.
Increasing the budget to 80 steps per start for both dynamics models
raised declared Bates convergence from 3 to 10 of 12 panels. The largest
change in short-expiry RMSE was below 0.002 index points and the ranking
did not change. Nine Bates panels reached a parameter bound at the larger
budget, so the fitted jump parameters are not a robust market estimate.
See [baseline aggregates](spxw_bates_pilot.json) and the
[80-step sensitivity](spxw_bates_pilot_80_steps.json), reproducible by
adding `--more-iterations` to the benchmark command.

## Reproduce

Build with `fpm build --profile release`, then supply the built
`heston_essvi_holdout` and `european_parity_chain` executables:

```sh
python tools/test_bates_calibration.py --model-exe /path/to/heston_essvi_holdout
python tools/test_spx_heston.py --parity-exe /path/to/european_parity_chain
python tools/benchmark_spx_bates.py /path/to/options_sample_2022H2.zip \
    --model-exe /path/to/heston_essvi_holdout \
    --parity-exe /path/to/european_parity_chain --jobs 6 --output spxw_bates_pilot.json
```

Only fixture regeneration (`test_bates_calibration.py --generate`)
needs QuantLib-Python. All market quotes stay local; the pilot output
is aggregate, with no row-level market data. The Fortran regression
`fpm test --target test_bates_calibration` checks the public fitter and
both rank regimes without Python.
