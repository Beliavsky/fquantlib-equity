# SPXW holdout benchmark: more training strikes

Densifying the training grid reduced quadratic interpolation error
substantially. At 25 training strikes per expiry, primary-split OTM
RMSE fell from 0.739 to 0.167 index points. It barely changed at 31.
All methods and tiers priced the same 216 holdouts per split; no results
were dropped due to fitting failures. Quadratic interpolation passed the
calendar check on every panel.

## Same-strike results

| Split | Training strikes per expiry | Median training gap | Quadratic OTM RMSE | SVI OTM RMSE | Quadratic spread misses | SVI spread misses |
|---|---:|---:|---:|---:|---:|---:|
| Primary | 19 | 70 | 0.739 | 0.198 | 14 | 29 |
| Primary | 25 | 40 | 0.167 | 0.172 | 3 | 21 |
| Primary | 31 | 35 | 0.166 | 0.176 | 3 | 25 |
| Alternate | 19 | 70 | 0.090 | 0.192 | 9 | 28 |
| Alternate | 25 | 40 | 0.044 | 0.194 | 3 | 28 |
| Alternate | 31 | 35 | 0.034 | 0.194 | 2 | 28 |

Gaps and errors are in index points. Spread misses count strike pairs
with either leg outside its original spread, out of 216 per row.
The original primary wide-gap cohort (34 holdouts with training gaps of
at least 100 points at the 19-strike tier) saw quadratic RMSE shrink
from 1.858 to 0.410 by 25 strikes, with almost no further change at 31.
The number of primary holdouts in wide gaps fell from 34 to 6, and in
the alternate split from 26 to 2. Every remaining wide gap had **no
eligible unused interior strike** by the 25-strike tier. This refers
to the filtered quote pool, not the set of all listed contracts.

Adding quotes to reach 25 knots per expiry had the largest benefit.
These results do not make a case for raising the joint solver limit
solely to fix the remaining wide gaps in this sample; those gaps are
limited by eligible quote availability. Other markets or less aggressive
filters could produce a different conclusion. These are same-day
holdouts, not forecasts.

## Protocol and reproducibility

- Source: [HistoricalData.net free H2 2022 options sample](https://historicaldata.net/samples.html).
  Use the same six PM-settled SPXW snapshots, eligibility filters,
  expiry selection, rate construction, and held-out strike ranks as the
  [original holdout benchmark](SPXW_HOLDOUT_BENCHMARK.md). Both cutoffs
  leave identical holdouts at every density. No data file or market
  predictions are redistributed.
- Start from the original 19 training strikes per expiry. In the
  widest *fillable* training bracket, insert the eligible unused
  strike nearest its midpoint. Break width and midpoint ties toward
  the lower strike. Repeat to 25, then continue with the same set
  to 31. Keep the original outer endpoints. Held-out strikes are
  forbidden additions even when closest to the midpoint. No prices
  enter the gap-selection rule after the common eligibility filter.
- Recalculate parity forwards, repair, and calibrate on each density's
  training data only. The maximum observed change in forward relative
  to the 19-strike tier was 0.172 index points across both splits.
  Choose the quoted OTM leg using the baseline training forward and
  keep that leg fixed for scoring all tiers. Price each tier with its
  own fitted forward. The result is a test of adding training quotes,
  not a pure interpolation experiment at a fixed model or forward.
- Six expiries at the densest tier use 186 training knots, below
  the current 192-knot joint cap. All 36 expiry snapshots in each
  split reached 31. The JSON reports show coverage for each method,
  plus scores on the holdouts priced by both methods at all three
  densities. The full and common sample sizes happen to coincide here.

Build with `fpm build --profile release` and point `EXE` to the built
`european_parity_chain` executable. The raw sample ZIP is downloaded
separately from the source above.

```sh
python tools/benchmark_spx_density.py options_sample_2022H2.zip --exe "$EXE" --output density-primary.json
python tools/benchmark_spx_density.py options_sample_2022H2.zip --exe "$EXE" --holdout-offset 2 --output density-alternate.json
```

The aggregate reports included here are `spxw_density_primary.json`
and `spxw_density_alternate.json`. Run
`python tools/test_spx_density.py --exe "$EXE"` for the synthetic
selection and holdout-isolation checks.
