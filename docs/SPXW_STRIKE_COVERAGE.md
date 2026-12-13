# Strike diagnostics: interpreting coverage and model disagreement

This is a **qf-equity extension**. It does not port a QuantLib algorithm
or change the pricing grid's default interpolator.

The replay takes the same held-out strikes and training budgets from
the [127-date HistoricalData.net benchmark](SPXW_FULL_ARCHIVE.md) and
the [one-date Cboe replay](CBOE_SPXW_AND_PRICE_BOUNDS.md). It checks the
CLI brackets against original training strikes and the SVI comparison
against a separate `--svi` run. Source ZIPs are not redistributed.

## How well did the flags work?

For this replay only, a *wide gap* is at least 100 index strike points,
*price disagreement* is an absolute SVI/repaired price difference of at
least 0.50 points, and a *material error* is an absolute repaired-price
error of at least 0.50 points against the held-out out-of-the-money
midpoint. The thresholds are not part of the CLI. A flag's success is
measured separately against material errors and against either-leg
bid/ask misses.

| 2022 H2 split and budget | Material errors | Wide-gap alerts / errors caught | Disagreement alerts / errors caught | Either flag: alerts / errors caught |
| --- | ---: | ---: | ---: | ---: |
| Primary, 25 | 50 | 60 / 45 | 289 / 43 | 307 / 47 |
| Primary, 31 | 49 | 60 / 45 | 292 / 44 | 311 / 48 |
| Alternate, 25 | 8 | 33 / 0 | 299 / 3 | 328 / 3 |
| Alternate, 31 | 9 | 33 / 0 | 299 / 3 | 328 / 3 |

Each row has 4,572 holdouts. At 25 strikes in the primary split, the
wide-gap flag also caught 49 of 77 either-leg spread misses. It caught
none of 22 in the alternate split. Model disagreement is more common
than material error and can reflect a poor SVI estimate rather than a
poor repaired estimate. The two holdout splits use the same dates and
are not independent market samples.

At Cboe's 25-strike budget there were two material errors across the
two splits at 15:45 and end of day combined. Both flags caught both,
but this is only one separate market date. The wide-gap flag caught
three of three either-leg spread misses; disagreement caught two of
three. The 31-strike counts were the same. These are not thresholds
to switch methods by: report the brackets and disagreement, and let
the caller decide how to handle a gap.

## Reproduce

With Python 3.11+ and a release build of `european_parity_chain`:

```sh
python tools/benchmark_strike_coverage.py /path/to/options_sample_2022H2.zip \
  /path/to/217.zip --exe /path/to/european_parity_chain --jobs 6 \
  --output spxw_strike_coverage.json
```

The [aggregate JSON](spxw_strike_coverage.json) records each source's
checksum, the alert counts, and comparison availability separately.
Thresholds are expressed in index points for these SPXW samples.
