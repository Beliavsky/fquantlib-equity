# FD versus QdFp on a synchronized SPY snapshot

This is a qf-equity validation extension, not a QuantLib translation. It
does not change native pricing code, route eligibility, or the FD default.

## Reproduce

Download [Cboe Option EOD Summary sample 217](https://datashop.cboe.com/download/sample/217).
The script checks the archive hash. The ZIP and raw quotes are intentionally
not redistributed. Use Python 3 with the standard library:

```text
fpm build --profile release
python tools/replay_spy_chain_qdfp.py PATH_TO_CBOE_SAMPLE_ZIP PATH_TO_AMERICAN_CHAIN_EXECUTABLE
```

The executable is under `build/<compiler-and-flags>/app/`; use
`american_chain.exe` on Windows. Run without other benchmark processes. The
optimized Linux run used one OpenMP thread. There was no native Windows run.

The source is Cboe's August 25, 2023, 15:45 Eastern snapshot, not the EOD
snapshot or vendor-calculated IV. The screen holds standard SPY with positive
bid/ask sizes and strictly positive, ordered prices; it keeps every strike
having both calls and puts under that rule, without throwing away quotes below
a model price floor. September 1 and September 8 contribute 111 and 107 pairs.
Both expiries precede the [issuer's September 15 ex-date](https://www.ssga.com/au/en_gb/institutional/etfs/state-street-spdr-sp-500-etf-spy).
Carry is zero continuous dividend yield, no cash, and a common flat 5.30%
continuous rate proxy from the [August 24 SOFR observation](https://fred.stlouisfed.org/data/SOFR);
this is not an estimate of SPY financing. Maturity is 7 or 14 calendar days
divided by 365. Both engines see spot $440.79, the midpoint of the same
snapshot's underlying $440.78/$440.80 NBBO.

A usable midpoint or band means the CLI returned `ok` for that object.
A common band is disjoint when neither printed IV interval intersects the
other. A second count widens only QdFp using its reported numerical brackets;
that does not bound the FD discretization error. FD uses a concentrated
320-by-480 grid. The CLI is rerun three times per mode and timed end to end,
including CSV overhead; output must match across those repeats.

For each call the analytic Black–Scholes value is exact under these input
assumptions because there is no dividend and the rate is positive.
The check inverts each positive-time-value target independently by bisection
and reprices the CLI-reported IV with that same analytic formula. A target
can have a mathematical root but still be intentionally unreported because
volatility is poorly identified. A separate put-only replay doubles the FD
mesh for disagreements and the five largest common midpoint differences.
It is a discretization check rather than an independent American-price oracle.

The stock-endpoint reruns move only spot, not the option quotes, and re-invert
with QdFp. This checks ordinary underlying quote uncertainty separately from
differences between solvers. Nothing in a one-snapshot test establishes
speed or coverage across dividend dates, expiries or market regimes.


## Recorded Linux result

| Expiry | Side | Rows | FD mid | QdFp mid | FD band | QdFp band | Common band | Disjoint |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Both | Both | 436 | 261 | 262 | 325 | 325 | 325 | 0 |
| 2023-09-01 | C | 111 | 44 | 44 | 68 | 68 | 68 | 0 |
| 2023-09-01 | P | 111 | 83 | 84 | 91 | 91 | 91 | 0 |
| 2023-09-08 | C | 107 | 60 | 60 | 86 | 86 | 86 | 0 |
| 2023-09-08 | P | 107 | 74 | 74 | 80 | 80 | 80 | 0 |

- Median elapsed time: 69.243 s FD and 0.366 s
  QdFp, a 189.3× ratio on this no-cash panel.
- Common midpoint absolute IV difference, in volatility percentage points:
  median 0.00497, maximum
  0.05579. For both endpoints of common
  bands: median 0.00647, maximum
  0.10562. 0 bands
  still disjoint using the QdFp outer numerical bracket.
- FD analytical call check: 476 usable targets with analytic IVs, maximum IV error 0.07157 points; maximum analytic repricing error $0.00106/share. 114 of 590 mathematically invertible targets were not reported as reliable; 0 usable outputs had no root inside the control interval.
- QdFp analytical call check: 476 usable targets with analytic IVs, maximum IV error 0.01188 points; maximum analytic repricing error $0.00099/share. 114 of 590 mathematically invertible targets were not reported as reliable; 0 usable outputs had no root inside the control interval.
- Refined FD put check: 6 selected rows, 6 common reliable mids, 0 disjoint bands among 6 common bands.
- Spot $440.78 versus $440.79, QdFp only: median/max common midpoint shift 0.00731/0.10114 points; 0 mids reliable only at the midpoint spot, 0 only at the shifted spot.
- Spot $440.80 versus $440.79, QdFp only: median/max common midpoint shift 0.00731/0.09128 points; 0 mids reliable only at the midpoint spot, 0 only at the shifted spot.

See the [machine-readable aggregate](../benchmarks/spy_chain_qdfp_replay.json).

Neither engine reported a bid IV for the same 111 contracts; both reported
all 436 ask IVs. A band can be useful even if its midpoint fails the
one-point reliability cutoff. The one midpoint reported only by QdFp was a
September 1 put, and the doubled FD mesh also classified it as reliable.
Observed stock-quote uncertainty moved IV more than the engine difference
at both the median and maximum in this test, without changing midpoint
coverage. The outcome supports opt-in QdFp for compatible exploratory
no-cash chains; it does not test the FD route for in-life dividends or
justify changing the default.
