# Pricing SPY options from the SPX surface

[Back to features](FEATURES.md)

SPX options are European, cash-settled and PM-settled (SPXW). SPY options
are American, settle by delivery, and the ETF pays quarterly cash dividends.
Both track the S&P 500, and heavy arbitrage holds them together. So the SPX
surface should price SPY options once four things are handled:
- SPY's dividend timing;
- its expense ratio;
- the ratio between the two prices;
- early exercise.

`spx_spy` does this for one snapshot and asks where the two markets disagree.
It is an application. From the library it uses `black_price` and
`bsm_implied_vol` (`qf_equity`) and the finite-difference American pricer with
cash dividends (`qf_fd`).

## Running

The input is a folder written by `tools\yahoo_daily_snapshot.py` (`info.txt`,
`levels.csv`, `spx.csv`, `spy.csv`). Use an evening snapshot, when the bids
and asks are live.

```
fpm run --profile release spx_spy -- c:\data\yahoo_options\20261221 --csv spy_model.csv
```

- **Options.** `--nx 200 --nt 200` set the FD grid; `--expense 0.000945` sets
  SPY's expense ratio.
- **Run time.** About 20–30 seconds. Doubling the grid to 400×400 changes
  premia by less than a cent and the summary ratios by 0.002.
- **`--csv`** writes one row per SPY option with:
  - the matched SPX strike and its mid, bid and ask volatilities;
  - the European value, the premium and the model value (with both forwards);
  - the model band;
  - SPY's European-equivalent volatility.

## Method

1. **SPX forwards, discounts and volatilities.**
   - **Expiries used.** PM-settled SPXW where listed. Some quarterly and
     monthly SPY expiries (June, September and December 2027, January 2028)
     have only the AM-settled SPX monthly in Yahoo's list; the AM monthly is
     used there, at the same calendar time.
   - **Forward regression.** For each expiry, call-minus-put mids are
     regressed on the strike, weighted by the inverse squared spread, over
     pairs within a band that widens with maturity.
   - **Rate curve.** Short-dated slopes are too noisy to identify the
     discount. Free fits of 30 days or more within 0.5 percent of their
     median (22 fits) give a linear curve, r(t) = 4.47 + 0.49 t percent. Every
     forward is refitted with that discount.
   - **Volatilities.** Black volatilities of the out-of-the-money mid, bid and
     ask are interpolated linearly in total variance against log(K/F).
2. **SPY forward projected from SPX.**
   - **Holdings.** SPY holds q index units plus cash A_t: the index
     dividends received since the last ex-date, less accrued expenses.
   - **Ex-dates.** The cash is paid out on the ex-dates, the quarterly SPX
     monthly expiries (2027-03-19, 06-17, 09-17, 12-17).
   - **Index dividends.** From the SPX forwards: present value S − D F,
     converted to nominal amounts.
   - **q.** Pinned by SPY put–call parity on the one-day expiry:
     q = 0.0994778.
   - **Result.** F_y(T) = q F_x(T) + A_T, and each dividend is the
     accrued cash at its ex-date.
3. **SPY forward from SPY calls.**
   - A SPY call with no ex-date before expiry is European. So the SPY forward
     is also fitted to the SPY calls within 10 percent of the money, priced
     with the SPX volatility at the same forward moneyness (with the model
     premium after an ex-date).
   - This forward is independent of any assumption about put exercise.
4. **SPY prices.**
   - **European value.** Black on F_y with the SPX volatility at strike
     K F_x/F_y.
   - **Early-exercise premium.** The FD American value minus the FD European
     value, in the spot-jump cash-dividend model. Each dividend falls the
     evening before its ex-date, so a call expiring on an ex-date can be
     exercised on the Thursday. The spot is set so the model forward is F_y.
   - **Model price** = European value + premium. A band comes from the SPX
     bid and ask volatilities.

## Results, 2026-12-21 snapshot

25 SPY expiries from 1 to 396 days, 5,716 options within 30 percent of the
forward. 2027-05-21 has no usable SPX chain.

**Forwards.** The pure-SPX projection and the SPY calls agree:

| Expiry | Days | F_y projected | F_y from calls | Difference |
|---|---|---|---|---|
| 2026-12-31 | 10 | 732.893 | 732.843 | −0.05 |
| 2027-01-29 | 39 | 735.386 | 735.457 | +0.07 |
| 2027-02-26 | 67 | 737.739 | 738.103 | +0.36 |
| 2027-03-19 (ex-date) | 88 | 738.427 | 738.418 | −0.01 |
| 2027-06-17 (ex-date) | 178 | 746.011 | 746.430 | +0.42 |
| 2027-12-17 (ex-date) | 361 | 762.176 | 762.272 | +0.10 |
| 2028-01-21 | 396 | 766.127 | 765.804 | −0.32 |

- **Dividends.** The March 2027 SPY dividend implied by the SPY calls is
  $1.251, against $1.258 projected from SPX. Later quarters have too few SPY
  expiries to estimate; the projection is used for them.
- **Parity forwards.** Put–call parity with the model premia removed gives
  forwards 0.1–1.9 higher than the calls beyond the first week. That gap is the put finding below.

**Prices.**
- **Containment.** The model lies inside the SPY bid–ask for 68 percent of
  options with the call-implied forward, and 65 percent with the pure-SPX
  forward. Out of the money, the mean absolute error equals the spread:

| abs(log(K/F)) | OTM n | inside | mean abs error | mean spread |
|---|---|---|---|---|
| 0–0.01 | 256 | 44 percent | $0.18 | $0.15 |
| 0.01–0.03 | 501 | 46 percent | $0.12 | $0.13 |
| 0.03–0.06 | 631 | 43 percent | $0.11 | $0.12 |
| 0.06–0.12 | 889 | 48 percent | $0.11 | $0.10 |
| 0.12–0.31 | 856 | 61 percent | $0.07 | $0.07 |

- **Volatilities.** SPY's European-equivalent volatilities sit 0–0.17
  points below SPX's (median by expiry). The exception is the one-day
  expiry, where SPY is 0.8 points higher; the quotes may not be synchronous
  at the close.
- **Early-exercise premium.**
  - For puts within 6 percent of the forward, the market's premium (SPY mid
    minus the European value from SPX) is **0.74** of the model's over
    expiries of 20 days or more. With the pure-SPX forward it is 0.69.
  - By expiry the ratio runs 0.7–0.93. It falls to 0.5 on the March ex-date
    expiry and 0.6–0.7 on the quarter-end expiries.
  - At one year the model premium is $5.00 and the market's $3.93.
- **Call premia.** Calls expiring on an ex-date carry up to $1.43 of model
  premium, from exercising on the Thursday to collect the dividend.

## What the disagreement means

- **Consistency.** Forwards, dividends and European-equivalent volatilities
  are consistent between the two markets within SPY's one-cent to ten-cent
  spreads. So an SPX surface prices SPY calls, and out-of-the-money SPY
  puts, to within the spread.
- **Puts.** SPY puts are cheaper than an optimally exercised American put
  priced at the SPX box rate: they carry about three quarters of the
  early-exercise premium. Possible reasons include:
  - put holders who finance at less than the box rate;
  - exercise that is not optimal;
  - market makers who price the premium conservatively.

  One snapshot cannot tell them apart.
- **For pricing SPY from SPX:** use the forward from the SPY calls, or the
  projection, which agrees within about 40 cents. Scale the model put premium
  by about 0.75, or fit the scale per expiry.

## Limits

- **One snapshot.** Yahoo's after-close bids and asks may not all be
  synchronous. SPY's spot close is at 4:00 pm, which is why parity pins q.
- **Later dividends.** Dividends after March 2027 are projected from SPX
  forwards, which are sensitive to the discount curve. The printed rate curve
  has a residual standard deviation of 0.24 percent.
- **Constant volatility in the premium.** The premium uses one volatility
  per option. A local-volatility premium would differ slightly for deep
  in-the-money puts.

## Next

- **Price IWM options from SPY options and daily OHLC history**
  (`iwm_from_spy`).
  - **Model.** Write IWM's log return over each option's life as
    β log(SPY_T/SPY_0) + ε, with ε independent of SPY.
  - **SPY part.** Take SPY's risk-neutral density from its smile, after
    removing the early-exercise premium as `spx_spy` does (or start from
    SPX).
  - **β.** Estimate from overlapping returns at the option's horizon, with
    a separate β for down markets, since correlation rises in selloffs.
  - **Residual.** Forecast its volatility from range estimators (Yang–Zhang,
    or Garman–Klass plus the overnight gap) with GARCH or HAR.
  - **Combine.** Convolve the scaled SPY density with the residual's
    density, shift the mean to IWM's forward (its own dividend yield), price
    European payoffs, and add the FD early-exercise premium with IWM's cash
    dividends.
  - **Quick check.** For at-the-money vols,
    σ²_IWM = β² σ²_SPY,implied + λ σ²_ε. λ, the premium on IWM's own
    volatility, is expected near 1; calibrate it, with the down-market β,
    against IWM quotes.
  - **Outputs.** The share of IWM quotes that contain the model, the implied
    λ, and the hedge: β-weighted SPY options plus IWM delta, leaving the
    residual vega.
  - **Data needed.** IWM chains in `tools/yahoo_daily_snapshot.py` (`CHAINS`
    and `LEVELS`) and a daily IWM OHLC file from Yahoo.
