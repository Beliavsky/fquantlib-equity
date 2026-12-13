# eSSVI versus SABR on SPXW wing quotes

A **qf-equity benchmark extension**, not a new QuantLib port. This tests the
three existing fitting workflows, with identical held-out quotes and a common
training-only forward and discount for each expiry. Pricing defaults do not
change.

## Design

- Use the [HistoricalData.net H2 2022 free sample](https://historicaldata.net/samples.html).
  The original ZIP and each used daily member are verified by SHA-256. The
  manifest has 127 sessions; take four evenly spaced chronological positions
  per month (24 dates), without looking at model errors or held-out quotes.
  These are EOD archive marks with unknown quote age, **not** the timestamped
  Cboe 2023 snapshot. Archive underlying closes and proxy Treasury curves are
  taken as supplied. The earlier
  [holdout benchmark](SPXW_HOLDOUT_BENCHMARK.md) discusses close discrepancies
  and the rate convention.
- Use PM-settled European SPXW only, 10 to 220 days to expiry. In each session,
  deterministically choose six distinct expiry slots nearest 18, 33, 60, 90,
  140 and 190 days among expiries with adequate central training. This selection
  ignores wing availability. The log-moneyness cutoffs and original quote
  eligibility are unchanged from the
  [Cboe wing study](NOARB_SABR_SPXW.md): train within ±.05 relative to spot,
  test strictly outside ±.05 and within ±.20, OTM puts below and calls above.
  Wing quotes neither select dates/expiries nor enter training or parity.
- Fit using OTM IVs inferred from positive, noncrossed midpoint quotes whose
  spread is no more than half the midpoint. Central put/call pairs alone provide
  the parity-forward estimate, with the archive Treasury par yields treated
  as proxy zero rates. Keep at most 64 training strikes per expiry, sampled
  evenly on each side if necessary while keeping the inner and outer endpoints.
  All three fits receive the same strikes and mids.
- Doust and Hagan retain their native single-expiry, fixed-beta (.50),
  quote-vega IV objectives and existing parameter bounds. eSSVI is the
  existing native **joint** daily price-space fit: parity-consistent call
  prices reconstructed from the identical OTM mids, then evaluated analytically
  at the fitted expiries, including wings. It shares information across
  maturities and enforces the fitter's sufficient strike/calendar shape
  conditions. This compares whole workflows; it is not a controlled comparison
  of functional form with identical loss and parameter count.
- Prices inside the observed bid–ask are hits. A nonprice is never a hit, and
  error aggregates exclude it rather than imputing zero. The report records
  all eligibles, pairwise common eSSVI/Hagan and three-model common samples,
  calls and puts, maturity buckets, each expiry, and same-date RMSE votes. No
  calendar interpolation or implied volatility extrapolation across dates is used.

## Results

All 24 sessions supplied six expiries. There were 16,195 eligible wing
marks. Native eSSVI priced all of them; native Doust priced 15,793 and
native Hagan priced 14,867. The native Hagan no-convergence status affected
18 of 144 fits, versus four for Doust; it is not a claim that the model
has no price. Every eSSVI fit used expiry-specific skew.

| Shared test sample | Common rows | eSSVI RMSE | Hagan RMSE | eSSVI inside spread | Hagan inside spread |
|---|---:|---:|---:|---:|---:|
| All common wings | 14,867 | 1.593 | 1.892 | 2,902 (19.5%) | 3,129 (21.0%) |
| Downside puts | 8,163 | 1.271 | 1.867 | 1,918 (23.5%) | 1,698 (20.8%) |
| Upside calls | 6,704 | 1.912 | 1.921 | 984 (14.7%) | 1,431 (21.3%) |

RMSE is in SPX points. On common marks eSSVI reduced RMSE by 15.8% and won
17 of 24 sessions by RMSE. It also had a lower mean distance outside the
spread (0.925 vs 1.090 points). Pooled hit rate nonetheless favored Hagan:
eSSVI improved downside hits, but Hagan's upside advantage was larger.
On the 14,465 marks all three priced, the RMSEs were 1.591 eSSVI, 1.909
Hagan, and 2.571 Doust, with hit counts 2,856, 3,056 and 2,313 respectively.
An independent multistart SciPy calibration using QuantLib 1.44's Hagan
formula and the same quote-vega objective priced all 16,195 rows. On
that full common sample, eSSVI/Hagan RMSE was 1.594/1.886 and spread
hits were 3,066/3,276. The same 17 versus 7 session RMSE wins remained.
Thus the directional result did not depend on the 18 native Hagan
no-convergence statuses. No method should replace the default on this
evidence alone.

## Reproduce

Run from the project root. Download the sample ZIP separately; do not place
it in the release tree. The replay scripts use the Python standard library.

```sh
fpm build --profile release
fpm run --profile release essvi_fit_wings < fixtures/essvi_fit_wings.txt
python tools/benchmark_essvi_sabr_archive.py options_sample_2022H2.zip \
  --sabr PATH_TO_NOARB_SABR_CALIBRATE --essvi PATH_TO_ESSVI_FIT_WINGS \
  --jobs 4 --output replay.json
python tools/test_essvi_sabr_archive.py
# Optional independent Hagan control; requires SciPy, NumPy, QuantLib 1.44.
python tools/check_essvi_sabr_archive_hagan.py options_sample_2022H2.zip \
  --essvi PATH_TO_ESSVI_FIT_WINGS --output hagan-control.json
```

The `ESSVI_EXE` environment variable enables the optional analytic Black-limit
test against the native executable. The source archive and raw quote rows
are not redistributed. Only aggregate results are in the checkpoint.
