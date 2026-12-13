# Opt-in fixed-point IV for the American chain

This is a **qf-equity extension**. Finite differences remain the default.
The input CSV has not changed. Use the fixed-point route with:

```sh
fpm run --profile release american_chain -- fixtures/american_chain_qdfp.csv fixtures/example_cash_schedules.csv --bid-ask --engine=qdfp
```

`--engine=fd` is identical to omitting the flag, including the legacy output
columns. With `--engine=qdfp`, each eligible row uses the Ju-seeded,
[QdFp-confirmed IV solver](QDFP_IMPLIED_VOL.md). The row must be American
with continuous exercise, no scheduled in-life cash event, nonnegative
flat funding and continuous dividend yield, and inputs in the supported
QdFp domain. The opt-in still sends these rows to finite differences:

- An in-life cash schedule, including an explicit zero cash event.
  The original schedule validation runs before engine selection.
  A dated schedule consisting only of later events is inactive for this expiry.
- European contracts, explicit exercise or variance calendars, curve
  inputs, signed carry outside QdFp, expiry and other out-of-domain inputs.
- Any row in a `--refine` run, because that flag compares two finite-difference
  grids. `--concentrated` affects only rows actually using finite differences.

A quote outside the fixed-point price range, at the deterministic lower
bound, or too ill-conditioned remains flagged. It is **not** silently retried
using finite differences. Locked quotes reuse the midpoint solve and add
zero bid/ask evaluations. Crossed/invalid quotes remain rejected before
engine selection.

## Reading the CSV

Opt-in runs append `iv_engine` and `iv_engine_reason`; a rejected row has
neither. `iv_num_lo` and `iv_num_hi` are the checked QdFp volatility bracket
for the midpoint. `--bid-ask` adds the analogous bid/ask brackets and
`iv_num_band_status` (separated, locked, overlap, reversed, or unavailable).
These are **numerical brackets around individual inversions**, not the
bid–ask interval. If the two numerical brackets overlap beyond their
shared edge, the band width is withheld rather than sorting the outputs.
If only the ask is usable, no bid IV or two-sided width is invented.

For QdFp rows, `reprice_error` uses a fresh model evaluation at the reported
midpoint IV, and that evaluation is included in `evaluations`. Vega is the
slope across its confirmed price bracket. The midpoint half-spread divided
by that slope retains the existing one-volatility-point conditioning
threshold; a wide quote can produce an ill-conditioned trial IV.
`cap_price` is blank because the solver does not necessarily visit the
volatility cap. FD rows in opt-in runs keep the same original values,
statuses and evaluation counts. In particular, their evaluation counts are
still PDE prices, not QdFp calls.

```sh
fpm test --profile release test_chain_qdfp
python tools/test_american_chain_qdfp.py --exe /path/to/american_chain
python tools/benchmark_american_chain_qdfp.py /path/to/american_chain
```

The tests include exact no-exercise bid and ask vols of 19%/21%, a bid at
intrinsic with an independently invertible ask, and an American put checked
against an independent 8,192-step CRR price. Tests also compare legacy fields
for cash, signed-carry and European rows, and check dated-schedule rejection.

## Recorded CLI comparison

On 297 synthetic no-cash contracts, we centered a two-cent spread on each
QuantLib 1.44 fixed-point target (bids floored at zero). Both engines used
the same input file and reported midpoint, bid and ask. The FD comparison
used 320 by 480 concentrated steps. Median whole-process elapsed time over
three optimized Linux runs was 52.64 s for FD and 0.50 s for QdFp.

Both produced usable two-sided IV bands on the same 217 rows. The maximum
common bid or ask IV difference was 0.0436 volatility points, and none of
the reported bands were disjoint. FD classified 209 midpoint IVs as
reliable; QdFp classified 208, with the extra row marked ill-conditioned.
For the 208 common midpoint IVs, the median absolute difference was 0.0056
volatility points and the maximum was 0.0227. The largest absolute QdFp
midpoint repricing residual on these quotes was below $0.00047.

These are synthetic quotes from a fixed-point reference and comparisons
against one finite-difference grid, not evidence of market accuracy.
The speedup applies to this fully eligible panel, not to contracts routed to FD.
See [the machine-readable benchmark](../benchmarks/american_chain_qdfp.json).
