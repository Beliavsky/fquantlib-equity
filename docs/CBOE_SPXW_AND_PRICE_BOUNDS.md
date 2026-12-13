# External SPXW replay and fixed-knot price ranges

## Cboe replay

The [Cboe DataShop sample 217](https://datashop.cboe.com/download/sample/217)
contains SPXW quotes for August 25, 2023. The 15:45 ET and end-of-day
marks were run separately, without mixing quote times or SPX and SPXW
roots. They are two snapshots of **one trading day**, not two
independent dates. The quote file is a demonstration sample.

Use the same expiry, strike eligibility, holdout, and gap-filling rules
as in [the 2022 density test](SPXW_TRAINING_DENSITY.md). Six expiries
contributed 36 fixed holdouts per snapshot and split. Training forwards
were fitted from the corresponding training data and the proxy discount
curve used the [U.S. Treasury par rates for August 25, 2023](https://home.treasury.gov/resource-center/data-chart-center/interest-rates/TextView?field_tdr_date_value_month=202308&type=daily_treasury_yield_curve)
(1 month, 3 months, 1, 2, 5, 10 and 30 years, the same tenors as the
2022 study). As before, the par yields are treated as continuously
compounded proxy zeros, and expiration is date-only ACT/365F. Neither
source's vendor IVs or implied forwards are model targets.

| Split | Snapshot | SVI OTM RMSE, 19 / 25 / 31 | Quadratic repair OTM RMSE, 19 / 25 / 31 | Quadratic coverage |
|---|---|---:|---:|---:|
| Primary | 15:45 | 0.124 / 0.103 / 0.107 | 0.260 / 0.070 / 0.062 | 36 / 36 at each tier |
| Primary | EOD | 0.115 / 0.104 / 0.104 | 0.198 / 0.135 / 0.141 | 36 / 36 at each tier |
| Alternate | 15:45 | 0.112 / 0.113 / 0.114 | unavailable / 0.368 / 0.367 | 0 / 36, then 36 / 36 |
| Alternate | EOD | 0.106 / 0.106 / 0.106 | 0.280 / 0.067 / 0.067 | 36 / 36 at each tier |

RMSE is in index points. Independent SVI achieved 36 of 36 coverage in
every run. The 19-strike alternate 15:45 joint repair was infeasible, so
there is no common three-tier sample for that row. The displayed errors
are conditional on each method being available at that tier. The runner
re-estimates forwards at each density, so joint fit feasibility need not
be monotone even though training strikes are nested. No unavailable
price is treated as zero error or silently dropped from coverage.

Increasing density from 19 to 25 benefited quadratic repair on each
snapshot/split where both tiers were available, but it did not establish
one consistent winner over SVI. The 25-to-31 change was smaller and did
not always help. These are same-day interpolation results, not trading
or forecasting results.

## Fixed-knot price ranges

The new `--bounds` option shows how much repaired knots constrain a
query price without choosing linear or quadratic interpolation. On the
31-strike **2022** panels:

| Split | Queries | Median width, all queries | Remaining gaps ≥ 100 points | Median width, wide gaps | Maximum width, wide gaps |
|---|---:|---:|---:|---:|---:|
| Primary | 216 | 0.153 | 6 | 7.608 | 22.525 |
| Alternate | 216 | 0.136 | 2 | 4.068 | 6.237 |

The intervals intersected both observed quote spreads, after parity, on
all eight wide-gap holdouts. That does not mean the point estimates were
inside the spreads; it means the observed strikes did not uniquely
determine those prices. These intervals condition on the repaired
knots and forward of **one expiry**. They are not confidence intervals
or bid–ask spreads. Additional calendar constraints at the query strike
can narrow them.

## Reproduce

Use a release build, with `EXE` pointing to the built
`european_parity_chain` executable. Download the original Cboe sample
separately; the runner verifies its SHA-256 and reads the member ending
in `_cgi_or_historical.csv`. Use the original HistoricalData.net ZIP
for the gap-width results. Neither raw data source is distributed here.

```sh
python tools/benchmark_cboe_density.py 217.zip --exe "$EXE" --output cboe-primary.json
python tools/benchmark_cboe_density.py 217.zip --exe "$EXE" --holdout-offset 2 --output cboe-alternate.json
python tools/benchmark_spx_bounds.py options_sample_2022H2.zip --exe "$EXE" --output bounds-primary.json
python tools/benchmark_spx_bounds.py options_sample_2022H2.zip --exe "$EXE" --holdout-offset 2 --output bounds-alternate.json
```
