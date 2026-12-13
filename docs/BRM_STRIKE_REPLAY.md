# Brent BRM held-out strike replay

**qf-equity extension.** This adds a timestamp-aware snapshot adapter
and an out-of-sample replay for the Bachelier engine. It does **not**
include a live or historical BRM calibration result.

## Market data audit

- The target is [ICE Futures Europe BRM](https://www.ice.com/products/28881205/Crude-Future-Brent-1-Month-Calendar-Spread-Options):
  options on the difference between two fixed Brent futures deliveries.
  The underlying quotes must match the same two delivery months.
- The [Databento public ICE Europe MBP-1 samples](https://databento.com/tick-data#download-sample-data)
  were inspected for 2025-06-09. The futures sample has one named outright
  (the August 2025 Brent future); the options sample contains 2,247
  distinct nonblank symbols, all under the ordinary `BRN` family, no
  `BRM` symbol. The options sample is therefore not the intended
  exchange-listed BRM chain, and even the two fixed future legs are not
  both supplied in the public example. Ordinary Brent options are not
  a substitute, and neither is a synthetic spread made from their premiums.
- [ICE Futures Europe market data](https://developer.ice.com/fixed-income-data-services/catalog/ice-futures-europe)
  lists entitled best-bid/offer and history. The
  [ICE report center](https://www.ice.com/report-center) is useful for
  settlements but daily settlement levels are not a synchronized executable
  book. Confirm the exact product and coverage with your provider
  before obtaining historical data. No licensed feed was accessed or purchased.
  No third-party market quotes are redistributed with this project.

## Calibrate and score

Run the same CLI on a synchronized `PANEL.csv` in the format documented
in [Brent spread pricing](BRENT_SPREAD.md), with the additional option:

```sh
fpm run --profile release brent_spread_quotes -- PANEL.csv --train-strikes=2
```

The replay groups puts, calls, and duplicate quotes by strike, then fits
on the closest (N) distinct strikes to today's fixed-pair futures spread.
It includes all equidistant ties at the cutoff with a relative 1e−10
floating-point tolerance. Wider strikes are the test set. It will not score
a panel with no actual holdout or no original common volatility interval
in the training quotes. Incompatible training quotes still report the
training widening diagnostic. A held-out row's premium never changes
the training volatility. Rows with malformed or crossed quotes are
marked invalid; a held-out ask below intrinsic is a valid contradiction
to test, not silently dropped.

For each held-out option the CSV includes the premium at the midpoint
of the training volatility interval, the two prices at the endpoints,
and absolute distance to the held-out bid–ask interval, zero inside it.
Coverage codes: 0 unscored, 1 inside, 2 below bid, 3 above ask.
Envelope codes: 0 unscored; 1 all training vols support that held-out
quote; 2 some but not all do; 3 none do. The summary counts the chosen
midpoint, any-vol and all-vol coverage separately. **Any-vol coverage
is per quote**; it does not imply that one volatility fits all held-out
quotes. Row counts are contract quotes, not volume-weighted. Mean and
maximum misses are USD/bbl.

## Prepare an authorized quote export

If the provider gave a normalized event export, use
`tools/prepare_brm_snapshot.py` (Python standard library only).
It reads quote **states after each event**, not deltas or trades:
a cleared side must have blank prices and/or zero size. Normalize
the exchange's futures symbol to `BRN` here; `BRN` and `BRM`
are purpose-built input roles, not an assumption about every vendor's code.

```text
product,delivery_month,near_month,next_month,fixing,side,strike,timestamp_utc,sequence,bid,ask,bid_size,ask_size
```

- Futures: fill product `BRN`, delivery_month (`YYYY-MM`), timestamp,
  sequence, prices and sizes. Blank option-specific fields.
- Options: fill product `BRM`, near_month, next_month, fixing
  (`YYYY-MM-DD`), side `C` or `P`, strike, timestamp, sequence,
  prices and sizes. Blank delivery_month.
- Export both fixed futures and a single option expiry. Use a common UTC
  clock, nanosecond timestamps if available, and sequence to order equal
  timestamps for the same instrument. Use USD/bbl, not scaled integers.
  The parser rejects ambiguous same-timestamp/same-sequence states.
- It takes the latest record at or before the cutoff per instrument, then
  screens that state for stale, crossed, cleared or missing two-sided
  books. It will not reach back to an older valid quote after a clear.
  Futures mids form the input spread; audit JSON retains leg ages and the
  interval `[near_bid−next_ask, near_ask−next_bid]`. The native replay
  conditions on the midpoint, not on that entire leg interval, and its
  option time clock remains date-based. Do not use the replay for intraday
  same-day expiry before adding an intraday fixing clock.

Example (completely **synthetic** events):

```sh
python tools/prepare_brm_snapshot.py fixtures/brm_replay_events_synthetic.csv replay.csv \
  --audit replay_audit.json --source SYNTHETIC --as-of 2026-12-09T15:00:00Z \
  --near-month 2027-02 --next-month 2027-03 --fixing 2026-12-29 \
  --premium 2026-12-10 --payment 2026-12-31 --rate .04 --max-age-seconds 60
fpm run --profile release brent_spread_quotes -- replay.csv --train-strikes=2
```

Use fresh output paths. The two adjacent strikes tied near the money, so
three strikes trained the synthetic replay and eight options were held out.
All eight passed. Increasing one held-out bid and ask by $0.05/bbl left
the calibration exactly unchanged and reduced coverage to seven out of eight.
The altered quote missed by $0.03574/bbl and no training vol covered it.
These are test controls, not evidence of market performance.

Run `fpm test --profile release test_brm_replay` and
`python tools/check_brm_replay.py /path/to/brent_spread_quotes` to
reproduce the native and end-to-end checks. The old calibration-only CLI
is unchanged without `--train-strikes`.
