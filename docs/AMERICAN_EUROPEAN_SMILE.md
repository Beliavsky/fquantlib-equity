# European-equivalent smile from American bid and ask

**qf-equity extension, not a QuantLib port.** This implementation converts
one expiry at a time. It does not fit across maturities or automatically
repair conflicting quotes.

For each side and endpoint, it:

1. Inverts the American option price under the supplied cash schedule
   (separately with the spot-jump and escrowed-dividend models).
2. Reprices the same option as European, using that endpoint's model
   volatility and the same cash, rates and yield.
3. Inverts that European price to a **Black** volatility using the
   supplied reference forward and discount. This last volatility is
   not necessarily the model volatility returned by step 1.

Call and put intervals are intersected only when both full bands are
available. Disjoint intervals remain visible and never produce a common
node. One available side is marked `one_side`, not agreement; an
unreliable endpoint can leave a partially populated side without
contributing to the intersection. A legitimate zero-volatility bound
is retained; a flat or weakly identified inversion is not substituted.

The price-based parity interval is
`[K + (C_bid-P_ask)/DF, K + (C_ask-P_bid)/DF]`. It is computed independently
of the last Black inversion when both European price bands are available.
A parity conflict is conditional on the assumed inputs and the
conversion model; it is not proof of tradable arbitrage or of the
cause of the discrepancy. In particular the spot-jump stock floor can
make the model-implied forward depend on volatility for large payouts.
The runner does not alter the supplied reference forward.

## Run

```sh
fpm run --profile release american_european_smile < fixtures/american_european_smile.txt
fpm test --profile release test_american_european_smile
python tools/check_american_european_smile.py PATH_TO_AMERICAN_EUROPEAN_SMILE
```

Input header (whitespace delimited):
`spot time rate continuous_yield forward nx nt dividend_count strike_count`.
Use year fractions, continuously compounded rates and decimal yields.
Next give one `time cash_amount` row per strictly pre-expiry dividend
and then `strike call_bid call_ask put_bid put_ask` rows in increasing
strike order. Use `-1 -1` for a missing side; zero is a quote, not
a missing marker. The CLI assumes continuous American exercise. The
pure API can instead take an explicit `exercise_schedule` for
Bermudan conversion and exposes the cash/decision timing convention.

There are two output rows per strike, one for each dividend model.
Missing numeric outputs are blank. Status columns retain the two
American root statuses, book status, European reprice statuses,
equivalent Black statuses and overall band status. American root,
Black root and book codes are defined in `qf_fd_iv`, `qf_equity` and
`qf_fd_quotes`, respectively. In the new wrapper, −1 is missing,
−2 unavailable and −3 reversed after conversion. `gap` is lower
intersection endpoint minus upper endpoint before suppressing disjoint
nodes; positive is a conflict. IVs are decimals, not percentages.

The pure `build_american_smile` API creates an existing
`qf_surface:smile_slice` from the midpoint of each overlapping
Black IV interval; one-sided nodes require opt-in. It requires at
least two usable strikes. The interpolation is a diagnostic slice,
not a guarantee of strike arbitrage freedom. In particular, a
disjoint pair is not silently filled with a midpoint. A smooth,
no-arbitrage surface across expiries is a separate fitting task.

## Benchmarks

The fixture is synthetic; it prices American bid/ask quotes with
QuantLib's spot-jump engine at specified endpoint volatilities.
The optional oracle independently inverts and reprices 32 endpoints
in QuantLib 1.41 across the two models. Maximum errors were
0.00776 volatility points in American model IV, $0.000881 in the
European price and 0.00251 points in the equivalent Black IV.

### One SPY expiry across a distribution

The replay uses the September 15, 2022 close and September 23 expiry
from the [HistoricalData.net options sample](https://historicaldata.net/samples.html).
It reuses the [SPY replay assumptions](SPY_IV_CONVENTION_REPLAY.md):
$1.576871 as the next day's cash input (the previous distribution,
not the future realized amount), 2.76% flat financing, no additional
continuous yield, and the ex-dividend jump at the next morning's open.
The reference forward is $388.7783, derived from the $390.12 unadjusted
close and the assumed cash adjustment. The data does not provide a
timestamp proving the option quotes coincide with the underlying close.
The screen uses only raw quote information and contract metadata:
standard American PM contracts traded on the snapshot date, strike
within 6% of spot, bid at least $0.05, and a positive spread of at most
30% of midpoint. Vendor row data is not packaged.

```sh
python tools/prepare_american_european_spy.py options_sample_2022H2.zip local_spy.txt
fpm run --profile release american_european_smile < local_spy.txt > local_spy.csv
python tools/summarize_american_european_smile.py local_spy.csv local_spy.txt
```

For the fine-grid replay add `--space 640 --time 960` to the preparation
command. The raw options data remains subject to the vendor's
[license](https://historicaldata.net/faq.html#licensing).

At the finer 640×960 grid, the 50 screened strikes gave 35 two-sided
converted Black bands and 15 strikes with one usable side per model.
All 35 pairs were disjoint for the supplied forward, with median gaps
of 3.72 volatility points for spot jump and 3.73 for escrowed. Switching
the dividend model moved any comparable call-band midpoint by at most
0.0091 volatility points and any put midpoint by at most 0.0014.
The 320×480 grid gave the same pair statuses.

Each of the 35 European price-pair intervals implied a higher forward
than $388.7783. An ex-post forward near $389.63 is compatible with
33 of those 35 intervals **holding the converted prices fixed**;
no single forward satisfies all 35. That is a diagnostic, not a
recalibrated model or evidence that a given timestamp or input is
wrong. In particular a different spot used in the original American
inversion can also change the European-equivalent prices. See
`benchmarks/american_european_spy_summary.txt` for the aggregate run.
