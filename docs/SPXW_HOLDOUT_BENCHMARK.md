# SPXW holdout benchmark

## Findings

All four methods priced all 216 held-out strike pairs on each of two
disjoint splits of six 2022 snapshots. Independent SVI had the lowest pooled
price error on both. eSSVI materially improved on SSVI but did not match
independent SVI on these snapshots. All 90 fitted SVI date-pair checks
passed on the observed overlapping range in each split; this is not a
tail or global calendar guarantee. Piecewise-linear repair was sensitive
to the split: OTM RMSE changed from 2.732 to 0.738.

Errors are in **SPX index points**, measured against the original held-out
OTM midpoint. A spread miss counts a strike pair if **either** fitted leg
is outside its original bid–ask spread. Availability denominators include
unpriced queries; here the common support and full holdout were identical.

| Method | Primary OTM RMSE | Primary OTM MAE | Primary misses / 216 | Alternate OTM RMSE | Alternate OTM MAE | Alternate misses / 216 |
|---|---:|---:|---:|---:|---:|---:|
| Independent SVI | 0.198 | 0.129 | 29 | 0.192 | 0.135 | 28 |
| Shared-skew SSVI | 0.906 | 0.677 | 125 | 0.810 | 0.622 | 123 |
| eSSVI | 0.360 | 0.265 | 66 | 0.370 | 0.271 | 70 |
| Piecewise-linear joint repair | 2.732 | 1.007 | 118 | 0.738 | 0.523 | 121 |


### Primary split by snapshot

| Quote date | Expiry range (calendar days) | Pairs priced by all | SVI RMSE | SSVI RMSE | eSSVI RMSE | Repaired RMSE |
|---|---:|---:|---:|---:|---:|---:|
| 2022-07-08 | 17–175 | 36 | 0.215 | 0.787 | 0.525 | 1.974 |
| 2022-08-16 | 17–168 | 36 | 0.113 | 0.912 | 0.249 | 2.110 |
| 2022-09-13 | 17–199 | 36 | 0.171 | 0.697 | 0.354 | 0.707 |
| 2022-10-13 | 18–169 | 36 | 0.082 | 0.902 | 0.199 | 1.158 |
| 2022-11-10 | 18–169 | 36 | 0.209 | 0.779 | 0.256 | 5.797 |
| 2022-12-14 | 16–198 | 36 | 0.311 | 1.254 | 0.456 | 1.000 |


## Method

- Source: [HistoricalData.net's free options sample](https://historicaldata.net/samples.html).
  The six fixed dates span July through December 2022. The program checks
  the source CSVs against their archive manifest checksums. Only European,
  PM-settled SPXW contracts were included (no AM/PM mixing).
- Include expiries 10–220 calendar days out. Match calls and puts by expiry
  and strike, require positive uncrossed quotes on both legs, discard
  duplicate legs and limit the universe to `abs(log(K/spot)) <= 0.12`.
  Require the spot-based OTM leg's spread to be at most half its midpoint.
- Choose distinct eligible expiries nearest to 18, 33, 60, 90, 140 and 190
  calendar days in that order, with earlier-expiry tie breaks. From each
  retain 25 strikes at evenly spaced ranks, including the endpoints. This
  keeps the training panel within the current joint solver's size limit.
- The primary split withholds strike ranks 4, 8, …, 24 within each expiry;
  the alternate split withholds ranks 2, 6, …, 22. Neither split removes
  the endpoints. These are same-snapshot interpolation tests, not
  forecasts for subsequent days.
- The held-out bid/ask observations are used only for selection eligibility
  and scoring, never for estimating the forward, repairing prices,
  fitting the models, or inspecting SVI calendar order. The discount
  curve comes from the [U.S. Treasury par rates](https://home.treasury.gov/interest-rates-data-csv-archive/)
  in the sample's manifest, linearly interpolated by maturity and treated
  as proxy continuously compounded zero rates. That is an approximation,
  not an option-implied funding curve. ACT/365F is applied to PM expiry
  dates without an intraday time adjustment.
- At each held-out strike, SVI and eSSVI prices are read from their grid
  modes. The same eSSVI grid call supplies the joint repair comparison.
  SSVI prices are evaluated independently from the calibrated SSVI
  parameters at the training forward using Black pricing. All four
  methods are trained on the same paired quotes. OTM side is chosen at
  the training forward. The calibration architecture implies a potential
  asymmetry: SVI fits each expiry separately, while SSVI and eSSVI
  impose calendar ordering during calibration.

Six snapshots from one underlying and half-year, deliberately downsampled
within each expiry, are not evidence of broader performance, a claim
about forecasts, or a trading backtest. The 432 scores are not independent:
the alternate split reuses the dates and much of the training data.

## Reproduce

Download the original `options_sample_2022H2.zip` from HistoricalData.net.
The raw archive, individual quotes, and fitted market outputs are **not**
distributed with qf-equity. Only aggregate diagnostics are included.
The archive used here has SHA-256
`8517b069f4d41e44f950dc79a3cdab694359b0fae91664190011e39dd8e48b76`.

Build the project with `fpm build --profile release`. Set `EXE` to the
built `european_parity_chain` executable (with `.exe` on Windows), then run:

```sh
python tools/benchmark_spx_holdout.py options_sample_2022H2.zip --exe "$EXE" --output primary.json
python tools/benchmark_spx_holdout.py options_sample_2022H2.zip --exe "$EXE" --holdout-offset 2 --output alternate.json
```

The checked-in `spxw_holdout_primary.json` and
`spxw_holdout_alternate.json` give coverage, per-method and common-support
scores, training repair statuses, and SVI calendar checks. Run
`python tools/test_market_benchmark.py --exe "$EXE"` to test the pipeline
using the synthetic fixture; changing withheld quotes must change
only the scoring, not the predictions.


## Quadratic interpolation and strike gaps

The v0.32.0 follow-up reused the exact same training and held-out strikes,
discount rates, forwards, and repaired knot prices. It changed only the
interpolator. A training gap is the distance in SPX points between the
nearest training strikes on either side of a held-out strike.

| Split | Linear OTM RMSE | Quadratic OTM RMSE | Linear OTM MAE | Quadratic OTM MAE | Either-leg misses: linear → quadratic |
|---|---:|---:|---:|---:|---:|
| Primary | 2.732 | 0.739 | 1.007 | 0.143 | 118 → 14 of 216 |
| Alternate | 0.738 | 0.090 | 0.523 | 0.055 | 121 → 9 of 216 |

All 12 fitted panels passed the calendar check and used the quadratic
interpolator. The primary split had 34 of 216 holdouts in training gaps
of at least 100 points; those accounted for 97.0% of linear squared
error. Linear RMSE in this bin was 6.781 points, versus 0.565 for
50–99.99 point gaps. The quadratic lowered the widest-gap RMSE to 1.858,
but the residual error there was large enough that independent SVI
still won on primary-split RMSE (0.198). The smoother had fewer spread
misses than independent SVI on both splits (14 vs. 29 and 9 vs. 28).
On the alternate split, it also had lower RMSE (0.090 vs. 0.192).
These comparisons apply only to these historical snapshots and strike
subsamples.

The supplementary JSON reports group the scores by training gap and
include the share of squared error in each bin. Reproduce those reports
with the same runner and source ZIP:

```sh
python tools/benchmark_spx_holdout.py options_sample_2022H2.zip --exe "$EXE" --quadratic --output quadratic-primary.json
python tools/benchmark_spx_holdout.py options_sample_2022H2.zip --exe "$EXE" --quadratic --holdout-offset 2 --output quadratic-alternate.json
```

`python tools/test_quadratic_repair.py` checks genuine quadratic values,
strike and calendar shape, and a fallback triggered by a minimum away
from endpoints and midpoint. Neither the raw market quotes nor
individual market forecasts are included in this package.
