# Linear interpolation between Andreasen–Huge expiries

**qf-equity extension**, not a QuantLib port. Neither calibrated AH
slices nor the default Andreasen–Huge price and local-volatility
queries change. The alternative is an opt-in, **price-only** query.

At the query strike compute `k = K/F(t)`. Take both calibrated
normalized call curves at this **same** normalized strike, blend them
using linear calendar-time weights, and multiply by the query's
`D(t) F(t)`. Recover the put by parity. This interpolates normalized
calls, not raw prices, fitted volatility coefficients, implied vols,
or local volatilities. The reconstructed volatility dynamics are
not the same as the native AH partial implicit step.

- Call `evaluate_ah_linear(surface,t,forward,discount,strike)` in
  `qf_andreasen_huge`. This pure elemental function returns only
  `call`, `put`, and `status`. The regular
  `evaluate_andreasen_huge` still returns its own local volatility.
- The alternative agrees with the original query at calibrated
  expiries. It returns invalid outside the first and last calibrated
  expiries or beyond the normalized strike grid. For an interior query
  it checks that the adjacent fitted rows are decreasing and convex
  in strike and ordered in normalized call price, within the
  documented floating-point tolerances in the implementation.
  If a bracket fails those checks, the alternative returns
  `qf_no_convergence` instead of repairing the surface. A convex blend
  preserves those row shape properties in exact arithmetic.
- The `ah_surface` CLI keeps the original columns and adds
  `ah_linear_call,ah_linear_put,ah_linear_status`.

## Controlled market comparison

We repeated the [127-session SPXW benchmark](ANDREASEN_HUGE_ARCHIVE.md)
on the [HistoricalData.net options sample](https://historicaldata.net/samples.html).
In each fit the AH calibrator ran only once. Native AH and linear AH
shared all the fitted prices, weights, forwarded quotes and discounts;
only their between-expiry price formula changed. eSSVI received the same
training and carry inputs. All reported holdouts were priced by all
three, and no raw market quotes are bundled.

The main test withheld the full fourth selected expiry on each day:

| Metric, 3,175 quotes | Native AH | Linear AH | eSSVI |
|---|---:|---:|---:|
| RMSE vs. OTM midpoint (index points) | 3.241 | 2.635 | 1.639 |
| Quotes inside bid–ask | 139 | 279 | 603 |
| Days with lowest RMSE of the three | 5 | 30 | 92 |

Linear interpolation reduced pooled error by **18.7%** versus native
AH and was better than it on **73 of 127 days**. That improved expiry
interpolation on this fold, but did not erase eSSVI's advantage.
At calibrated expiries, all 9,144 held-out strike prices were
unchanged between the two AH queries at reported precision.

The improvement **did not generalize**. Linear AH had higher pooled
RMSE than native AH at each of the other three interior expiries, and
eSSVI led at all four ranks:

| Omitted date (chronological rank) | Native AH | Linear AH | eSSVI |
|---|---:|---:|---:|
| 2nd | 3.536 | 3.747 | 2.660 |
| 3rd | 2.542 | 3.586 | 1.794 |
| 4th | 3.241 | 2.635 | 1.639 |
| 5th | 2.545 | 2.824 | 1.319 |

Doubling the grid to 2,049 nodes preserved the main test's daily
winners and changed the linear RMSE by less than 0.00003 index points.
The time rule matters, but replacing it with linear prices does not
make AH a better general missing-expiry interpolator in this sample.
Keep the linear method optional.

Reproduce with the updated `ah_surface` executable:

```text
python tools/benchmark_ah_archive.py options_sample_2022H2.zip AH_SURFACE EXE_PARITY --linear --jobs 4
```

Use `--nodes 2049` for the refined run and `--expiry-rank 1`, `2` or
`4` to hold out a different interior expiry. The native tests cover
both endpoints, fixed normalized strike with moving forwards and
discounts, put–call parity, strike/calendar shape, and rejection of
extrapolation. The archive regression also checks that replacing
holdout bid/ask values does not change prices or training diagnostics.

Results: [1,025 nodes](spxw_ah_linear_1025.json), [2,049 nodes](spxw_ah_linear_2049.json), [expiry-rank sensitivity](spxw_ah_linear_expiry_sensitivity.json).
