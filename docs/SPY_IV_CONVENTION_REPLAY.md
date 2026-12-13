# Exercise and variance convention replay on actual SPY option quotes

**qf-equity validation extension, not a QuantLib port.** This is a
model-input sensitivity study, not a trading backtest or an attempt to
identify which exercise model produced the market quote.

## Data and comparison design

- [HistoricalData.net's public options sample](https://historicaldata.net/samples.html)
  provides the SPY end-of-day option bid/ask and same-date unadjusted
  underlying close. The comparison uses the Thursday before the
  September and December 2022 distributions, and the following
  Thursday in each case. The archived quote-time field is blank:
  **the pre-dividend option quotes cannot be confirmed to be
  contemporaneous with the SPY close**. These are closing proxies.
- [Cboe DataShop's Option EOD Summary sample](https://datashop.cboe.com/option-eod-summary)
  gives a separate August 25, 2023 control, away from an ex-dividend
  date. This uses `bid_1545` and `ask_1545` and the midpoint of
  `underlying_bid_1545` and `underlying_ask_1545` from the same
  15:45 Eastern snapshot. The source sample also has a different EOD
  snapshot; those fields are not mixed into this comparison.
- Flat rate proxies are U.S. Treasury one-month observations for the
  dates ([September 2022](https://home.treasury.gov/resource-center/data-chart-center/interest-rates/TextView?field_tdr_date_value_month=202209&type=daily_treasury_yield_curve),
  [December 2022](https://home.treasury.gov/resource-center/data-chart-center/interest-rates/TextView?field_tdr_date_value=202212&type=daily_treasury_yield_curve),
  [August 2023](https://home.treasury.gov/resource-center/data-chart-center/interest-rates/TextView?field_tdr_date_value=202308&type=daily_treasury_yield_curve)),
  interpreted in the model as annualized continuously compounded
  proxies, not as a fitted short-dated financing or borrow curve.
  No continuous dividend yield is added on top of cash distributions.
- The two cash ex-dates are September 16 and December 16, 2022
  ([issuer distribution history](https://www.ssga.com/au/en_gb/individual/etfs/state-street-spdr-sp-500-etf-spy)).
  To avoid using an amount potentially published after the quote, the
  primary cash input is the previous quarter's distribution
  ($1.576871 and $1.596398). The actual amounts ($1.596398 and $1.781400)
  are used in a separately labeled sensitivity, not a forecast.
  See [issuer filings for distribution amounts](https://www.ssga.com/library-content/products/fund-docs/etfs/apac/jp/Securities_Report_SPY.pdf#page=47)
  and [advance September ex-date notice](https://announcements.asx.com.au/asxpdf/20220909/pdf/45dy6n2nt663f5.pdf#page=1).

Selection did not use model IV or exercise results. Require standard
SPY contracts with 1–14 calendar days to expiry, strike/spot in
[0.94, 1.06], bid at least $0.05, ask strictly above bid, and spread
at most 30% of quote midpoint. The HistoricalData.net rows must have
traded on that date; Cboe rows must have both NBBO sizes positive.
Select two eligible expiries nearest 1 and 8 days (3 and 7 for Cboe),
then choose per side the strikes closest to nine fixed moneyness
targets, dropping duplicate selections. This is a deliberately small,
liquidity-screened panel, not all SPY quotes.

All modes use the same input quotes, cash amounts, spot, rates and
nominal finite-difference dimensions. The runner models cash at
09:30 on the ex-date, before that day's closing exercise decision.
It can therefore include same-day ex-dividend expiry. Valuation and
future decision/expiry times are one common daily clock time, at
16:00 (15:45 for Cboe); this fixes a comparison convention, not a
statement about an exchange or broker exercise cutoff. December 26
is excluded from business-day decisions. The alternative modes are:

1. Daily exercise with today's decision available.
2. Daily exercise after today's decision, a cutoff stress case.
3. Daily exercise with today available and closed-day variance
   weight 0.25, holding weekday volatility fixed.
4. Same 0.25 relative weight and daily exercise, but normalized so
   the total expiry variance is unchanged at a given IV parameter.

## Metrics

A pair is eligible for IV comparison only when both model runs
produce reliable bid **and** ask endpoints. The band's center is the
mean of its two endpoint IVs, not the separate IV of the price
midpoint. The main count asks whether the absolute center shift
exceeds the **full continuous-American IV width** on that contract.
A separate count records disjoint intervals. Failed fits remain in
the availability denominator and are not treated as zero shifts.
Weighted, non-normalized IV is a **different parameterization**;
use the normalized clock comparison to isolate the timing of variance.

## Results

The refined grid (640×960 nominal steps) covered 171 contracts:

| Cohort | Reliable paired bands / selected | Daily with today | Daily after cutoff | Daily, 25% weight, fixed weekday vol | Daily, 25% weight, fixed total variance |
|---|---:|---:|---:|---:|---:|
| 2022 dividend eves | 55 / 70 | 10 | 10 | 40 | 10 |
| 2022 week-after controls | 58 / 69 | 0 | 0 | 32 | 0 |
| Cboe 15:45 control | 23 / 32 | 1 | 1 | 21 | 2 |

Model columns count shifts larger than the original full bid–ask IV
width, among paired bands. In each cohort the paired denominator is
the same across all four modes.

- **Every dividend-eve daily-exercise flag was a call expiring the
  next day**, the cash ex-date. Ten of 28 comparable call quotes
  were flagged; none of 27 comparable put quotes was flagged.
  All ten call intervals were disjoint from the continuous exercise
  intervals. None of the 58 paired week-after contracts crossed the
  threshold when only exercise was changed.
- **The large weekend-weight shifts were mostly a change of IV
  units.** With a fixed weekday volatility parameter, the median
  shift was +2.36, +2.77 and +2.31 volatility points in the three
  cohorts. Normalizing total expiry variance brought the medians to
  +0.029, +0.0005 and +0.0006 points, respectively. It did not remove
  the ten dividend-eve call shifts. Two timestamp-matched control
  puts crossed the threshold in the normalized run, versus one in
  the exercise-only run.
- **Availability matters.** The base continuous policy had usable
  bands on 136 of 171 selected contracts. The remaining 35 included
  24 with one available endpoint and 11 with neither. Across the
  342 endpoints, 26 were outside payoff bounds and 20 were
  unbracketed at the attempted volatility cap. These results do
  not establish stale quotes or arbitrage. On the dividend eves
  the after-cutoff variant returned six additional usable bands
  relative to the baseline; they cannot enter a paired comparison.
- **The grid is not driving the headline counts.** The 320×480
  and 640×960 grids had identical pairing and threshold membership
  in all 12 cohort/convention comparisons. The largest change in
  a paired center shift across the two grids was 0.0045 volatility
  points. Using the subsequently realized cash amounts on the
  dividend-eve rows at 320×480 changed the daily exercise result
  from 10/55 to 11/53. The window around the dividend remained
  the main exception, but the exact counts are input-dependent.

The large one-day call differences are a reason to validate the
ex-dividend exercise convention, **not** evidence to switch the
American default. The timestamp-matched data are only a control;
a synchronized pre-dividend panel with independently verified
exercise cutoffs is needed to distinguish a genuine market
convention from a closing-price mismatch. No calibration to market
weekday/weekend variance was performed.

Aggregate tables and grid checks are in `benchmarks/spy_iv_*`; no
contract-level quotes are packaged.

## Reproduce

Download the vendor samples from the links above. HistoricalData.net
data use and attribution are governed by its
[license](https://historicaldata.net/faq.html#licensing); obtain the
Cboe ZIP via “Download sample.” Their raw ZIPs, prepared per-contract
panel and per-contract model output are not included in this release.

```sh
python tools/prepare_spy_iv_panel.py options_sample_2022H2.zip 217.zip local_spy_panel.csv
fpm run spy_iv_conventions --profile release -- local_spy_panel.csv 320 480 > local_coarse.csv
fpm run spy_iv_conventions --profile release -- local_spy_panel.csv 640 960 > local_fine.csv
python tools/summarize_spy_iv_panel.py local_fine.csv local_summary.csv --coarse local_coarse.csv
```

Add `--realized-eves` to the prepare command to reproduce the cash-amount sensitivity.

`tools/test_spy_iv_replay.py` uses only the synthetic smoke fixture,
not external vendor files. Treat any apparent change comparable to
grid sensitivity or quote/underlying timing error as inconclusive.
