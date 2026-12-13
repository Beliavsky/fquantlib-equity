# Equity option scenario P&L

This is a **qf-equity extension**, not a QuantLib port. Given a single-underlying book,
it holds the valuation date, rates, yield, and cash dividends fixed and reprices every
leg under each spot and volatility shock. It reports mark-to-model changes, not realized
P&L or a simulation of tomorrow's markets.

From the directory containing `fpm.toml`:

```sh
fpm run --profile release option_scenario -- fixtures/scenario_positions.csv fixtures/scenario_shocks.csv 2026-12-05 103 0.04 0.00 fixtures/scenario_dividends.csv
```

Redirect stdout to a CSV file if desired. The command takes the positions file, shocks
file, ISO valuation date, base spot, continuously compounded flat risk-free rate and
continuous dividend yield (as decimals), an optional dividend file (or `-`), and optional
finite-difference space and time step counts (both default to 200). Use `-` to set
explicit grid counts without a cash dividend file. Dates use Actual/365 Fixed.

- Positions: `id,side,exercise,strike,expiry,volatility,quantity,multiplier`.
  Use `C` or `P`, `E` for European or `A` for American, ISO expiry dates, and decimal
  volatility (e.g., `0.24` for 24%). Quantities are signed: negative is short.
  A multiplier of 100 maps per-share prices to a standard 100-share contract;
  use the actual multiplier for adjusted contracts.
- Shocks: `id,spot_pct,vol_points`. A row of `-5,3` for the two numeric fields
  multiplies spot by 0.95 and adds 0.03 to each leg's own base volatility. These
  are parallel shifts at fixed contract strikes, not surface recalibration.
- Dividends: `ex_date,amount`, sorted by increasing date with one row per ex-date.
  Amounts are cash per share. Past events and events after a leg expires do not affect
  that leg. A cash event on valuation or on any leg's expiry is rejected, since an
  ISO date alone cannot specify the event order. Use zero continuous yield when
  the cash schedule already includes all expected dividends.

Input is plain unquoted CSV with the headers shown and optional blank lines.
IDs consist of letters, digits, underscores, hyphens or periods. `BASE` and `TOTAL`
are reserved respectively for the built-in zero shock and position total.
A shock causing a negative volatility is rejected, with no partial CSV emitted.

The built-in `BASE` and each stress emit one row per leg plus a `TOTAL` row.
Unit prices are unsigned; values use signed quantity times multiplier. P&L is
the change from the common base mark. Overall P&L is the sum of signed leg changes.
European legs without in-life positive cash dividends use analytic Black–Scholes.
American legs and European legs with in-life cash dividends use the existing
concentrated finite-difference solver. American exercise is recomputed under each
scenario. For large shocks, near-expiry positions, or a pending dividend, check
sensitivity to a finer grid before relying on the result.

The `pure` Fortran API is `qf_scenario_pnl:scenario_pnl`. Result arrays are indexed
by (leg, scenario); inspect `status` before reading them. A failed base mark has
`bad_scenario=0`; `bad_leg=0` denotes a failure not tied to one contract.
