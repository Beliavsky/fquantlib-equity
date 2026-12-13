# LiRS versus Brent on archived SPXW bids and asks

This is a **qf-equity benchmark extension**, not a new QuantLib port. It
tests the existing LiRS path, including Brent fallback, against the
unchanged default on the same input rows.

The source is the [HistoricalData.net July–December 2022 sample](https://historicaldata.net/samples.html),
used locally; the source quotes and the intermediate CSVs are not
distributed. The script checks every daily file hash against the archive
manifest. Include only European PM-settled SPXW contracts. Retain either
bid or ask independently when present, exclude crossed quotes and
duplicate contract keys, and never replace a missing side with zero.

Use ACT/365 calendar time, linearly interpolated vendor Treasury rates
as discount-rate proxies, and parity at the two-sided call/put strike
nearest the official spot close. When no positive parity forward is
available, use zero dividend yield. The same rates and implied carry go
to both solvers. The 2022 archive has no quote timestamps; for expiry-day
PM rows use T=0, so these measure the expiry guard and *not* intraday 0DTE
inversion. A nonintrinsic quote then lands outside the expiry payoff;
this does not establish that the original quote was invalid at observation.

## Reproduce

```sh
fpm build --profile release
python tools/benchmark_lirs_spxw.py ARCHIVE.zip --exe PATH_TO_OPTION_CHAIN \
  --probe PATH_TO_LIRS_ARCHIVE_PROBE --scratch-dir DIRECTORY_WITH_FREE_SPACE \
  --output aggregate.json
```

The tool stages around 210 MB of temporary normalized CSV for the full
archive. Add `--days 2 --repeats 1` for a smaller smoke test.
`lirs_archive_probe` reads the exact same CSV as `option_chain`, then times
both solvers on already-loaded arrays. CLI timing includes starting the
program, reading/parsing the CSV, computing output Greeks and formatting
the output to the null device, but not writing a disk output file or
compiling. Order alternates on repeated runs. The aggregate archives
only counts, maximum errors and times, never quotes.

## H2 2022 results

The [aggregate report](spxw_lirs_archive.json) covers all 127 sessions.
There were 3,167,371 bid or ask observations and no solver-status
differences. For the 2,838,263 usable IVs, the largest absolute difference
was 5.6e-14 in decimal volatility; the largest LiRS repricing error was
1.82e-12 SPX points. Brent fallback was used in 7,215 cases, about 0.25%
of usable IVs. Positive-maturity quotes outside the model bounds under
the shared fitted forward and discount factors were retained in the
status counts rather than filtered to improve apparent coverage.

| Expiry | Quote sides | Usable IVs | Brent fallback | Solver speedup | CSV speedup |
|---|---:|---:|---:|---:|---:|
| Expiry day, T=0 | 74,339 | 0 | 0 | Not an inversion | 1.00× |
| 1–7 days | 418,756 | 345,112 | 223 | 1.43× | 1.09× |
| 8–30 days | 1,084,079 | 990,673 | 841 | 1.56× | 1.07× |
| 31–90 days | 864,864 | 809,782 | 2,157 | 1.42× | 1.04× |
| 91+ days | 725,333 | 692,696 | 3,994 | 1.46× | 1.07× |

Across positive maturities, sum of bucket times: 4.47 s vs 3.02 s for
in-memory inversion, and 34.41 s vs 32.30 s for the CSV workflow
(about 6% less elapsed time). These are GNU/Linux single-process results.
LiRS remains opt-in; CSV parsing, formatting and other fixed work
dominate this CLI measurement.
