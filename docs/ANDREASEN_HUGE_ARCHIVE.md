# Andreasen–Huge vs. eSSVI on 127 SPXW sessions

**qf-equity benchmark extension**, not another QuantLib port.
The Fortran pricers and their defaults are unchanged from 0.121.0.

## Result

The single-day Cboe conclusion held up across the **127 EOD sessions**
in the [HistoricalData.net free options sample](https://historicaldata.net/samples.html)
(July–December 2022). Andreasen–Huge (AH) did better at filling in
missing strikes on fitted expiries. eSSVI did better at filling in an
unfitted expiry. The following figures are paired, with no missing
predictions from either model.

| Holdout | Quotes | Midpoint RMSE (AH / eSSVI) | Inside bid–ask (AH / eSSVI) | Better daily RMSE (AH / eSSVI) |
|---|---:|---:|---:|---:|
| Strike, primary | 4,572 | 0.161 / 0.427 | 4,460 / 2,848 | 119 / 8 |
| Strike, alternate | 4,572 | 0.063 / 0.430 | 4,555 / 2,860 | 127 / 0 |
| Whole expiry, fourth selected date omitted | 3,175 | 3.241 / 1.639 | 139 / 603 | 5 / 122 |

Prices are in SPX index points. RMSE is against the held-out OTM
midpoint, not an implied-volatility error. Grid refinement from 1,025 to
2,049 nodes kept all daily winners; no pooled RMSE moved by more than
0.00013 index points. AH still had 4/762, 5/762 and 67/635 optimizer
nonconvergence flags in the three primary-grid runs, respectively;
these are visible in the results and were **not** used to filter
predictions. A finite prediction is not a convergence certificate.

The expiry ranking was not driven by choosing the fourth date. Dropping
each of the four interior dates in turn (one separate fit per date and
session) yielded the following RMSE:

| Omitted date's chronological rank out of six | AH | eSSVI | Daily eSSVI wins / 127 |
|---|---:|---:|---:|
| 2nd | 3.536 | 2.660 | 93 |
| 3rd | 2.542 | 1.794 | 86 |
| 4th | 3.241 | 1.639 | 122 |
| 5th | 2.545 | 1.319 | 102 |

Even eSSVI missed most spreads on the fourth-date holdout. Its advantage
is relative, not evidence that it can reliably quote an unseen expiry.
This benchmark is one underlying and one six-month period; it is not
a trading test or a direct comparison with QuantLib's implementation.

## Design

- Retain European-style PM-settled SPXW quotes, matching calls and puts
  by expiry and strike, with positive uncrossed quotes and the existing
  liquidity and moneyness filters. Select six expiries near 18, 33, 60,
  90, 140 and 190 days and 25 strikes per expiry on each trading day.
- For the strike tests, hold out every fourth interior strike with
  offsets 4 and 2, respectively. Keep the end strikes in training.
- For the missing-date test, remove every quote at the fourth
  chronological expiry, or another interior rank for sensitivity.
  That expiry never enters fitting or parity estimation. Interpolate
  its log forward from the closest bracketing training forwards. Both
  models share the same proxy discount and forward on every query.
- Use OTM mids converted to calls by parity as the common fit target.
  Score the same OTM leg from the shared forward for both models.
  Daily winner is lower paired midpoint RMSE; dates are descriptive
  counts, not statistically independent trials.
- Verify each daily input against the vendor manifest. The deliverable
  includes aggregate metrics only, not the source quotes.

## Reproduce

Build qf-equity with `fpm build --profile release`; point the Python
tool at the built `ah_surface` and `european_parity_chain` executables.
Download the H2 2022 options sample from the provider first.

```text
python tools/benchmark_ah_archive.py options_sample_2022H2.zip AH_SURFACE EXE_PARITY --jobs 4 --output results.json
```

Use `--nodes 2049` for the refined replay. `--expiry-rank 1`, 2, 3, or 4
runs the selected interior expiry only (numbering the interior dates
from 1). `--dates 2022-08-16` runs a single session. The test script
`tools/test_ah_archive.py` can also take `--archive`, `--pricer`, and
`--parity` to verify that changing the held-out bid/ask prices leaves
both predictions and training diagnostics identical.

Input archive SHA-256:
`8517b069f4d41e44f950dc79a3cdab694359b0fae91664190011e39dd8e48b76`.

Results: [1,025 nodes](spxw_ah_archive_1025.json),
[2,049 nodes](spxw_ah_archive_2049.json),
[expiry-rank sensitivity](spxw_ah_archive_expiry_sensitivity.json).
