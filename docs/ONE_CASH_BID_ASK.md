# Bid–ask fits around a known cash dividend

This is a **qf-equity extension**, not a QuantLib port. It uses the same
European model as [point-quote calibration](ONE_CASH_CALIBRATION.md),
which remains unchanged. Rates, yield, cash amount, ex-date, volatility
change time, and wing mass are supplied. One cash event only. The model
floors the stock at zero when the dividend is applied.

```text
fpm run --profile release one_cash_bid_ask_demo
fpm test --profile release test_one_cash_bid_ask
```

Use `fit_one_cash_bid_ask(setup, quotes)` from `qf_cash_calibration`.
Construct quotes as `cash_bid_ask_quote(side, strike, t, bid, ask, before_cash)`.
Time is in years. On the ex-date, set `before_cash=.true.` for pre-drop
settlement; the default is post-drop. Bid and ask are nonnegative prices
per share, and locked quotes are accepted. Supply at least one quote
for each stage: through the change time, after the change through the
ex-date, and after the ex-date.

The fitter works in order: core, wing, post-dividend vol. At each stage
it finds the volatility values whose prices fit all the stage's spreads,
holding earlier-stage volatilities at the midpoints of their reported
bands. The wing volatility cannot be below the chosen core volatility.
The search runs within 3% to 120% annualized volatility.

- `vol_low(j)` and `vol_high(j)` describe the **conditional** band for
  stage `j`, in decimal annual volatility units. A wide feasible band
  shows that the stage's spreads do not tightly pin down its volatility.
- `widening(j)` is the minimum uniform enlargement **per side** (subtract
  from each bid, add to each ask) at the current fixed earlier values. It
  equals the smallest possible maximum distance outside any stage quote's
  original spread. It is in currency per share. The solver treats misses
  at or below `price_tol` (spot times 1e-9) as zero for feasibility.
- `feasible(j)` means the stage can match the original quotes within that
  price tolerance. If false, the reported band is for the widened quotes,
  and subsequent stages still run using its midpoint.
- `status=qf_ok` means all three stages were evaluated, not that all are
  feasible. If a post-drop put expiring on the ex-date changes direction
  as wing volatility varies, the fitter reports `qf_ill_conditioned` and
  the input index in `unsupported_quote`. Such a spread can have disjoint
  ranges; the current single-band representation does not approximate them.

These are neither statistical confidence intervals nor joint feasibility
bounds. A later conflict could disappear with different choices within
earlier bands. Widening alone does not distinguish bad inputs, settlement
mismatches, and model misspecification.

Keep entire expiry/strike pairs out of the fit (both rights), then apply
`check_one_cash_quote(fit%model, holdout)` elementally. Its `miss` is zero
inside a spread, otherwise the distance to the nearer edge. The example
forms synthetic spreads around independent point-price fixtures and
compares narrow, wide, and deliberately inconsistent training sets.
The holdout quotes are never used by the calibrator.
