# SVI versus quadratic repair on the full 127-date SPXW sample

**Quadratic repair was better for well-covered strikes in this archive.**
It priced every test quote and beat SVI on the majority of trading dates.
The main exception was a small group of wide gaps in the primary split,
where SVI had much lower pooled error. Keep the interpolation default
unchanged pending more independent data. The separate Cboe replay was
mixed, so this is not a ranking across market datasets.

## Results

Each row has 4,572 withheld call/put pairs, or 36 per date. RMSE is
against the midpoint of the out-of-the-money leg in index points. The
day-level winner is the method with lower RMSE on that day's common
prices. Both methods priced all holdouts; the quadratic path did not
fall back to linear interpolation on any of them.

| Split | Target training strikes per expiry | SVI RMSE | Quadratic RMSE | Dates won, SVI / quadratic | Either-leg spread misses, SVI / quadratic |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary | 25 | 0.2256 | 0.1379 | 29 / 98 | 794 / 77 |
| Primary | 31 | 0.2277 | 0.1339 | 27 / 100 | 799 / 73 |
| Alternate | 25 | 0.2801 | 0.0587 | 0 / 127 | 922 / 22 |
| Alternate | 31 | 0.2588 | 0.0574 | 1 / 126 | 895 / 17 |

Dropping the original six development dates leaves quadratic repair
ahead on 94 and 96 of 121 primary dates at 25 and 31 strikes,
respectively, and 121 and 120 of 121 alternate dates.
The two splits are not independent samples because they use the same
dates and overlap in training quotes. There were no ties or unpriced
dates in this replay.

### Why coverage matters

Bins use the distance in index points between the two **training**
strikes bracketing each holdout. These are the results at the 25-strike
budget; the JSON includes both budgets.

| Bracketing gap | Primary holdouts | Primary RMSE, SVI / quadratic | Alternate holdouts | Alternate RMSE, SVI / quadratic |
| --- | ---: | ---: | ---: | ---: |
| Under 25 | 59 | 0.118 / 0.076 | 44 | 0.168 / 0.112 |
| 25 to under 50 | 2,965 | 0.226 / 0.044 | 3,088 | 0.287 / 0.045 |
| 50 to under 100 | 1,488 | 0.223 / 0.080 | 1,407 | 0.266 / 0.078 |
| 100 or more | 60 | 0.315 / 1.091 | 33 | 0.341 / 0.106 |

The 60 primary holdouts in gaps of at least 100 points were 1.3% of
that split but accounted for 82% of quadratic repair's squared error
at 25 strikes. They still numbered 60 at 31 strikes and accounted for
87% of the quadratic squared error. More strikes reduced errors in
other parts of the surface but did not solve these gaps. The alternate
split does not support a universal 100-point switch to SVI. Report
bracket width as a diagnostic rather than baking in that threshold.

## Method and reproducibility

- The source is the same HistoricalData.net free 2022 H2 sample used in
  the [six-date benchmark](SPXW_HOLDOUT_BENCHMARK.md). Every date listed
  in the manifest was processed, every daily file matched its checksum,
  and no date was excluded. This is all **127 dates**, not every option
  in the ZIP. Each daily panel selects six PM SPXW expiries using the
  original maturity and quote filters. The two carried-forward Treasury
  curves in the manifest are preserved; par yields are proxies for
  zero rates, not calibrated discount curves.
- Start with 25 selected strikes and withhold every fourth interior
  strike starting at position 4 (primary) or 2 (alternate). Starting
  from the 19 remaining training strikes, fill the widest brackets
  using other eligible, non-held-out strikes. The training sets are
  nested. All 762 expiry-date panels reached 25 knots; nine in each
  split did not reach 31. Both methods use the same training at each
  tier and may re-estimate the parity forward at that tier. The scoring
  leg stays fixed using the training-only 19-knot forward; the runner
  records spot-based fallback counts, which were zero here.
- Both methods are evaluated at the actual withheld strike. Absolute
  errors, midpoint RMSE, coverage and date votes are recorded separately
  from spread misses. A spread miss means the prediction is outside the
  held-out spread by more than 1e-8 index points. A nonprice is counted
  in the coverage denominator, not treated as a zero error. Both
  same-tier and four-way common subsets are reported.
- The quotes are archived standing bids and asks, not executable
  trades. Per-quote freshness is unavailable for these dates. These
  are retrospective interpolation tests, not trading returns or a live
  test of pricing reliability.

Only aggregate metrics and code are included; obtain the archive from
the source referenced in the [original benchmark](SPXW_HOLDOUT_BENCHMARK.md).
Build the executable with `fpm build --profile release`, then run:

```sh
python tools/benchmark_spx_archive.py /path/to/options_sample_2022H2.zip \
  --exe /path/to/european_parity_chain --jobs 6 --output spxw_full_archive.json
python tools/test_spx_archive.py
```

The [aggregate JSON](spxw_full_archive.json) includes the input SHA-256,
all dates, per-date coverage and winners, gap buckets, and the results
without the six development dates. No raw market quotes are included.
