# Fitted eSSVI wings and local-volatility repricing

This is a **qf-equity extension**, not a QuantLib port. The new
`qf_dupire:essvi_wing_local_vol` subroutine takes the same fitted slices,
times and original strike ranges as `essvi_local_vol`, plus a positive
maximum absolute log-forward moneyness for the extrapolation. It returns
a Dupire result and an `in_wing` flag. The flag is true only when the
coefficient was successfully evaluated outside the original range. The
query continues the fitted formula, without clamping implied or local
volatility. It still rejects invalid fits, weak densities and negative
calendar derivatives. Existing calls do not change. There is no new
time extrapolation: the separate short-end clock is still opt-in.

## Market replay

The [Cboe DataShop sample 217](https://datashop.cboe.com/download/sample/217)
contains SPXW quotes for 2023-08-25. This replay used the 15:45 ET snapshot,
six expiries, 150 training call/put pairs, and 36 held-out strikes. Each
strike's call and put were withheld together before parity, repair and fit.
The out-of-the-money leg, selected using the training-implied forward, was
scored against its closed bid–ask interval. The archived data itself is
not included. Reproduce from the original ZIP with:

```sh
fpm build --profile release
python tools/benchmark_essvi_wings.py cboe-sample-217.zip \
  --parity-exe /path/to/european_parity_chain \
  --wing-exe /path/to/essvi_wing_replay --dense-table
```

Use the `build/.../app/` binaries (on Windows, `.exe`). Omit
`--dense-table` to replay the smaller coefficient table. The Fortran
harness sees repaired training prices and held-out strikes, never
held-out bid–ask prices.

The short-end clock was linear in every run. In normalized forward
units, the pricing process starts at 1, with zero drift and discount;
prices are converted back with the expiry discount times forward.
Time steps land on each expiry knot. The model's time derivative can
jump at a knot, so coefficient interpolation is separate on each side.
Only log-forward moneyness within the sampled coefficient table is
used. The width multiplier is applied to the fitted ATM standard
deviation; the solver also includes strike offset and a drift-width
allowance. The maximum wide-grid log extent was about 1.165, versus
the shared table cap of 1.1765.

### Results in index points

| Domain setting | Space/time intervals | Max error against analytic eSSVI, base table | Dense table |
|---|---:|---:|---:|
| 4 | 400 / 900 | 0.04090 | 0.05257 |
| 6 | 600 / 900 | 0.03573 | 0.02530 |
| 9 | 900 / 900 | 0.03150 | 0.02407 |
| 9, refined | 1800 / 1800 | 0.02190 | 0.01269 |

With the dense table, widening from 4 to 9 moved the price by up to
0.04511. Increasing resolution at the same wide domain moved prices by
up to 0.01282. Changing width and changing resolution are different
experiments; the nonmonotone error on the smaller domain illustrates
that table and PDE errors can partially cancel.

All four grids were inside the spread at the same 22 of 36
held-out strikes as analytic eSSVI. The remaining 14 misses were
already present in analytic eSSVI. Making the grid wider did not fix
those misses.

Across the dense table's 2,173,086 coefficient samples, 1,979,597
were flagged as wings. This is a count of sampled grid coordinates,
not a probability or a fraction of prices. Minimum density factor
was 0.2592 and minimum calendar derivative was 0.01008. These are
sampled checks, not a mathematical certificate between samples or
beyond the tested cap. The experiment holds the wing formula fixed;
it does not establish insensitivity to a *different* wing
completion or validate American prices from this surface.
