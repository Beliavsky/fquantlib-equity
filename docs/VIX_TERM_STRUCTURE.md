# VIX futures term structure

`qf_vix_term` turns a snapshot of SPX option strips and VIX options into a VIX
futures curve. For each contract it reports four prices:

- the SPX-implied price from model-free replication;
- its Jensen upper bound;
- the VIX options' own parity forward;
- the quoted future.

The gaps between them measure how far the SPX and VIX markets disagree
(Hülsbusch and Kraftschik 2017; Van Tassel 2018).

```sh
fpm run --profile release vix_term_structure < fixtures/vix_term_structure_heston.txt
```

## Calendar

VIX futures and monthly VIX options settle on the **Wednesday 30 days before
the third Friday of the following month**. The standard AM-settled SPX
options expiring on that Friday span exactly the 30-day window of the
settlement VIX. Holiday rules:

- If that Friday is a holiday, count 30 days back from the business day
  before it. Good Friday 2019 moved the March 2019 expiry to Tuesday
  2019-03-19.
- If the result is not a business day, use the business day before it.
  Juneteenth 2024 moved the June 2024 expiry to 2024-06-18.

The caller supplies the holidays. Functions:

- `vix_expiry_day(year, month, holidays)` returns the settlement day.
- `vix_third_friday` and `vix_weekday` are the date helpers it uses.
- `vix_day` builds a day number from a date, and `vix_iso_text` formats one.
  Day numbers are the same as `qf_dates%iso_day`.

Times follow Cboe. `vix_minutes(valuation_day, valuation_minute, expiry_day,
expiry_minute)` counts minutes, and `vix_years` rounds down to whole minutes
and divides by 525,600. AM settlement is at 9:30 ET (`vix_am_minute` = 570)
and PM at 16:00 (`vix_pm_minute` = 960). VIX futures settle at the AM
opening. The valuation minute may be fractional: the Cboe example's 10:45:15
is 645.25, and gives T1 = 34,484 and T2 = 44,954 minutes as published.

## Curve construction

1. **SPX term variances.** Apply `vix_term` (Cboe rules; see [VIX.md](VIX.md))
   to each SPX expiry, AM monthlies and PM weeklies alike.
2. `vix_interpolated_variance(term_years, term_variance, t, ...)` interpolates
   total variance tσ² linearly, as Cboe's constant-maturity formula does.
   - Before the first term it uses that term's variance.
   - Beyond the last term it does **not** extrapolate. The status is then
     `qf_outside_bounds`, so the SPX expiries must reach the last VIX
     expiry + 30 days.
3. For a VIX expiry T, the forward variance over [T, T+30d] is
   `vix_forward_variance(T, σ²(T), T+30d, σ²(T+30d))`.
4. `vix_curve_point_from_quotes` applies `vix_futures_replication` to the
   expiry's VIX option premiums. It returns the price, the upper bound,
   Var(VIX_T) and the parity forward. Given a quoted price, it also returns
   `replication_gap` (price − quoted) and `parity_gap` (parity forward − quoted).

## Input format

```
valuation 2026-12-14 600          date, minutes after midnight ET
holidays 2                        count, then one ISO date per line
2026-12-25
2027-01-01
spx 6                             count, then per expiry:
2026-12-18 pm 0.04 301            date, am|pm, rate, nstrikes
2000.0 c_bid c_ask p_bid p_ask    rows (NaN for a null quote)
...
vix 3                             count, then per contract:
2026-12 0.04 24.0459 73           contract month, rate, quoted futures (NaN if none), nstrikes
8.0 call put                      rows: VIX option present values
```

The output is an SPX term table, then the VIX curve.

## Synthetic check

The fixture is a Heston market valued on 2026-12-14 at 10:00 ET:

- **Parameters:** v0 = 0.06, κ = 2, θ = 0.04, σ = 0.6, ρ = −0.7, S = 5000,
  r = 4% and q = 1.2%.
- **SPX:** six expiries from 2026-12-18 (PM) to 2027-03-19 (AM), strikes
  2000–8000 in steps of 20, quoted with bid = ask.
- **VIX:** options on strikes 8–80 for the Dec 2026, Jan 2027 and Feb 2027
  contracts, from `heston_vix_option`. The "quoted" futures are
  `heston_vix_future`.

| contract | expiry | Heston future | replicated | gap | parity gap | upper bound |
|---|---|---|---|---|---|---|
| 2026-12 | 2026-12-16 | 24.0459 | 24.0478 | 0.0018 | 4e−11 | 24.139 |
| 2027-01 | 2027-01-20 | 21.9942 | 21.9955 | 0.0013 | 3e−12 | 23.468 |
| 2027-02 | 2027-02-17 | 20.7872 | 20.8033 | 0.0161 | 4e−11 | 23.018 |

The SPX forward variance matches the model's E[VIX_T²] to 0.04–0.12%. The
largest gap, on the Feb 2027 contract, comes from interpolating total variance
across the four-week gap between 2027-01-22 and 2027-02-19. Heston's expected
variance curves as it mean-reverts, and a linear interpolation misses that.
Real markets have SPX expiries close to every VIX expiry, and the constant-
maturity formula makes the same interpolation. On market data, gaps beyond a
few hundredths come from the markets, not this calculation.

## Verification

`test/test_vix_term.f90` checks:

- The calendar: Oct 2022, Dec 2026 and Jan 2027 expiries, and the Good Friday
  2019 and Juneteenth 2024 cases.
- The Cboe example's minute counts, and the interpolation rules.
- The synthetic market end to end:
  - forward variance within 0.2% of E[VIX_T²];
  - parity forward within 1e−8 of the model's future;
  - replication within 0.05;
  - replication below the upper bound;
  - `qf_outside_bounds` when the 30-day window passes the last SPX expiry.
