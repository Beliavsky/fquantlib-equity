# Heston versus eSSVI on held-out SPXW strikes

This is a **qf-equity validation extension**, not another QuantLib port.
It compares two joint, multi-expiry models using held-out **strikes**.
It does not hold out expiries or test predictions on later trading dates.

## Results: eSSVI fit these held-out strikes better

Both models priced all 4,572 holdout pairs in each split and density
over the 127 dates. Errors below are for the fixed scored leg in each pair.

| Split | Target training strikes | Midpoint RMSE: Heston / eSSVI | Spread misses: Heston / eSSVI | Dates won on midpoint: Heston / eSSVI | eSSVI wins throughout quote box |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary | 25 | 1.9897 / 0.4192 | 3,677 / 1,773 | 1 / 126 | 116 / 127 |
| Primary | 31 | 1.9895 / 0.4226 | 3,684 / 1,760 | 1 / 126 | 115 / 127 |
| Alternate | 25 | 1.9683 / 0.4280 | 3,634 / 1,767 | 3 / 124 | 116 / 127 |
| Alternate | 31 | 1.9711 / 0.4295 | 3,631 / 1,766 | 3 / 124 | 116 / 127 |

No date was a robust Heston win across the entire bid–ask box. The
remaining dates were target-dependent. The mean distance outside the
scored spread (including zero for inside-spread quotes) was 1.089–1.106
points for Heston versus 0.115–0.118 for eSSVI.

Heston declared convergence on 95–98 of 127 panels per configuration.
eSSVI's convergence flag was true for all 127. Even restricting to
jointly converged panels, the four pooled Heston RMSEs were 1.685–1.780
versus 0.382–0.398 for eSSVI. Dropping the six original development dates
also leaves eSSVI ahead on 118–120 of 121 dates. The maximum observed
difference between fast and adaptive Heston prices at the selected
training fits was 1.18e-12 index points.

For **interpolating strikes on this archive**, prefer eSSVI over this
Heston fit with one parameter vector per date. This does not compare their extrapolation,
hedging or stochastic dynamics, or establish a ranking on other archives.
The [aggregate JSON](spxw_heston_essvi.json) includes date-level metrics,
per-model fit flags, and common-price coverage.

## Design

- The source and filtering are the same as in the [127-date archive replay](SPXW_FULL_ARCHIVE.md):
  the HistoricalData.net free H2 2022 sample, six PM-settled European-style
  SPXW expiries per day, and two interleaved holdout sets. Each split holds
  out 36 call/put pairs per date. The two densities target 25 or 31
  training pairs per expiry, adding strikes without ever using a held-out
  strike. Dates and splits are reused, so the table rows are not independent.
- Both rights at every test strike are removed together before estimating
  forwards or repairing prices. Within each date, split and training
  density, the models get the same repaired target prices, Treasury
  discount proxies, training-only parity forwards, and interior query
  strikes. The 19-strike, training-only parity forward picks the scored
  leg at both densities, even if adding strikes changes the fitted forward.
  As in the earlier benchmark, initial sample eligibility can depend on
  the observed spreads; this is distinct from using evaluation quotes to fit.
- eSSVI fits the shared shape and each expiry's constrained ATM variance and
  skew. Heston fits one five-parameter vector per panel, starts from two
  fixed seeds, and uses up to 24 accepted steps per start. It chooses the
  lowest training error among available iterates, not the lowest holdout
  error. Both are fitted by squared **price** error on the shared repaired
  targets (a panel-wide rescaling does not change the objective).
- Main tables use any available prediction and report fit statuses
  separately. In particular, Heston's best budget-limited iterate is
  not called a converged fit. Separate common-price results require both
  optimizers' convergence flags. A price is never substituted for a
  failed prediction. A blocked shared repair is counted in coverage.
- Heston has an opt-in fast calibration path: scaled 64- and 96-point
  Gauss–Laguerre rules must agree, or it falls back to adaptive shared
  quadrature. Every selected Heston fit's training prices are re-evaluated
  with the adaptive reference and an absolute difference above `1e-5`
  index points aborts the experiment. All Heston held-out prices use the
  adaptive reference, not the fast rule. The package's normal pricing
  and calibration defaults are unchanged.

## Scores

Prices, RMSE and distances outside spreads are in index points. Pooled
scores use common priced rows; coverage uses **every** withheld row.
A spread miss is more than `1e-8` points beyond the quoted bid or ask.

In addition to midpoint-based daily winners, the report bounds the
daily mean-squared-error difference for any target inside each observed
bid–ask interval. For Heston and eSSVI predictions `H,E` and an unknown
target `q`, the difference is `(H-E)*(H+E-2*q)`. Its extrema for each
quote occur at the bid or ask, so the date's endpoint bounds require
no sampling. If the bounds cross zero, the ranking can depend on the
targets. These are descriptive bounds on independently chosen targets
in the quote box, not confidence intervals or a no-arbitrage constraint.

These are historical quote-midpoint errors, not trading returns. The
archived quotes lack per-quote freshness and transaction information.
The comparison is conditional on the repair and carry conventions and
does not establish which model to use outside this interpolation task.

## Reproduce

Build with `fpm build --profile release`, then run:

```sh
python tools/test_spx_heston.py --parity-exe /path/to/european_parity_chain
python tools/benchmark_spx_heston.py /path/to/options_sample_2022H2.zip \
  --model-exe /path/to/heston_essvi_holdout \
  --parity-exe /path/to/european_parity_chain --jobs 9 --output spxw_heston_essvi.json
```

The test perturbs a withheld pair far enough that it would make training
parity infeasible if used, then checks that the actual calibration input
is unchanged. It also checks the paired endpoint calculation and unpriced
coverage. Use `--date YYYY-MM-DD` and optionally `--tier 25` for a smoke
run. The runner uses only the Python standard library and the compiled
Fortran executables. It writes aggregate metrics only. Obtain the
market ZIP separately; no raw or row-level market quotes are distributed.
