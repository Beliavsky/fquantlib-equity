# Calendar-aware price bounds on held-out SPXW strikes

This repeats the 31-strike training tier of the [training-density
study](SPXW_TRAINING_DENSITY.md). Each split has 216 holdouts across six
dates from the same HistoricalData.net SPXW sample. The training panel,
fitted forwards, repaired prices, and holdouts are unchanged from the
[strike-only audit](CBOE_SPXW_AND_PRICE_BOUNDS.md). The two splits reuse
the same market dates and are not independent samples.

| Split and subset | Holdouts | Median strike-only width | Median calendar-aware width | Largest calendar-aware width | Narrowed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary, all | 216 | 0.1532 | 0.1532 | 22.525 | 0 |
| Primary, gaps ≥100 points | 6 | 7.6083 | 7.6083 | 22.525 | 0 |
| Alternate, all | 216 | 0.1360 | 0.1360 | 6.237 | 0 |
| Alternate, gaps ≥100 points | 2 | 4.0685 | 4.0685 | 6.237 | 0 |

Widths are in index points. All ranges were available and remained
compatible with both bid/ask spreads after applying fitted parity.
In these panels, calendar ordering did not rule out either strike-only
endpoint at any held-out quote. It therefore did not substitute for
closer strike observations in the wide gaps. This is an empirical
result on these panels, not a claim about other dates.

## Construction and checks

At one query strike-to-forward ratio, consider the chord on every slice.
The only free price per covered expiry is at the new knot; existing knots
are pinned. Strike shape gives the largest allowable drop from the chord.
At any normalized strike, the effect of that drop is multiplied by a
nonnegative piecewise-linear hat equal to one at the inserted knot and
zero outside its bracket. The calendar inequalities cap late drops by
the original calendar slack plus the effect of early drops. Check those
inequalities at every knot in the pairwise union on the shared range.
Proceed in maturity order: the largest feasible earlier drop can only
loosen constraints for later dates. This gives the simultaneous largest
drops for a single query, with no general-purpose LP at runtime.
The all-chord solution gives the upper endpoint. Other queries each
get their own construction. Tiny negative baseline calendar differences
within the normalized price tolerance (2e-11) are treated as zero.

A ragged three-expiry witness has a strike-only call range of [6.50, 9.50].
An earlier slice ends before the query but binds at an original knot
inside the later slice's query bracket. The calendar-aware range is
[8.50, 9.50]. Additional witnesses cover a pinned query knot, identical
expiries that can move down together, and disjoint supports. An independent
SciPy/HiGHS LP with all expanded price nodes, ordinary slope inequalities,
and pairwise calendar rows matched 158 reported ranges.

Reproduce the two reports using the same archive specified in the density
study (raw data not included):

```sh
python tools/benchmark_spx_bounds.py /path/to/options_sample_2022H2.zip \
  --exe /path/to/european_parity_chain --calendar --holdout-offset 4
python tools/benchmark_spx_bounds.py /path/to/options_sample_2022H2.zip \
  --exe /path/to/european_parity_chain --calendar --holdout-offset 2
QF_SCIPY_ORACLE=1 python tools/test_calendar_bounds.py
```

Full aggregate results: [primary](spxw_calendar_bounds_primary.json)
and [alternate](spxw_calendar_bounds_alternate.json).
