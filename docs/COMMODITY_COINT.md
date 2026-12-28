# Cointegration of related commodities: the soybean crush and the crack spread

Soybeans are crushed into meal and oil. Crude oil is refined into gasoline
and distillate (heating oil, now ultra-low-sulfur diesel). A processing
margin cannot drift without bound: when it stays wide, plants run flat out,
and when it is negative they shut down. So the input and output prices
should be cointegrated. `qf_coint` provides the tests, and
`commodity_coint` applies them to the crush and the crack spread.

## Tests (`qf_coint`)

- **ADF.** The regression is
  Δy_t = a y_{t−1} + Σ_{i≤p} c_i Δy_{t−i} + d_t'δ + e_t, with the
  statistic t = a/se(a). The lag p is chosen by BIC, up to
  12 (T/100)^{1/4}, on a common sample. The half-life is
  log 0.5 / log(1 + a).
- **Engle–Granger.** The input's price is regressed on the outputs' prices
  and the deterministic terms, and the residual gets an ADF test.
- **Johansen.** This is the VECM
  Δy_t = αβ'(y_{t−1}, 1) + Σ_{i<k} Γ_i Δy_{t−i} + D_t'φ + e_t: case 2,
  with the constant only inside the cointegrating relations. The trace and
  maximum-eigenvalue statistics test the rank, with the VAR lag k chosen by
  BIC.
  - The loadings α come from the error-correction regressions, with OLS t
    statistics. They show which prices move when the margin is out of line.
  - An LR test of a known vector, β = Hφ, checks whether the physical
    yields are the cointegrating vector, given rank 1.
- **p-values.** All p-values are simulated, by default from 2,000 Gaussian
  random walks of the sample's length. The simulations use the same
  deterministic terms (here including the delivery-month dummies) and the
  same lags. This avoids copying asymptotic tables, and it gives the
  finite-sample distribution.
- **`test_coint` checks.**
  - The simulated 5% points match the published tables: ADF with a constant
    −2.867 (tables −2.87), Engle–Granger with two variables −3.41 (−3.34),
    and Johansen case-2 trace 9.28 and 20.27 (9.16 and 20.26).
  - ADF rejects a stationary AR(1) and does not reject a random walk.
  - Engle–Granger and Johansen recover a known cointegrating vector to 0.01.
    The LR test accepts the true vector (p 0.22) and rejects a wrong one
    (LR 587).

## Data

```
commodity_coint --system crush --rolling 5
commodity_coint --system crush --start 1990-01-01 --end 2005-12-31
commodity_coint --system crack-hu --rolling 5
commodity_coint --system crack-xb --rolling 5
```

The data are the Bloomberg daily panels in `c:\data\futures_panels`, which
stay outside the repository.
- **Legs.**
  - crush: soybeans, meal, oil;
  - crack-hu: crude, heating oil and unleaded gasoline (HU, 1986–2006);
  - crack-xb: crude, heating oil and RBOB (XB, from October 2005).
- **Contracts.**
  - The input (soybeans or crude) is its 2nd nearby contract, well away
    from expiry.
  - Each output is the earliest of its first three contracts that delivers
    in the input's delivery month or later, within 1.5 months. This matches
    the board-crush convention of December meal and oil against November
    soybeans.
- **Weekly.** Each week's last common date is kept.
- **Units.** Prices are converted to the margin's units.
  - Crush, in $/bushel: soybeans S/100; meal 0.022 SM (44 lb of meal per
    bushel, priced per short ton); oil 0.11 BO (11 lb of oil, in cents/lb).
  - Crack, in $/barrel: crude; heating oil and gasoline at 0.42 × cents per
    gallon.
- **Margins.** The physical margins are:

      board crush = meal + oil − soybeans                   ($/bu)
      3-2-1 crack = (heating oil + 2 gasoline)/3 − crude    ($/bbl)

  The gross processing ratio is log(output value) − log(input value).
- **Deterministic terms.** Every test has a constant, plus centered dummies
  for the input's delivery month, because the curves are seasonal by
  delivery month (gasoline in summer, heating oil in winter, new-crop
  soybeans).

## Results

### Unit roots of the legs

| | sample | log-price ADF p (input, out 1, out 2) |
|---|---|---|
| crack-hu | 1986–2006 | 0.80, 0.78, 0.76 |
| crack-xb | 2005–2026 | 0.08, 0.13, 0.02 |
| crush | 1972–2026 | 0.02, 0.01, 0.06 |
| crush | 1990–2005 | 0.02, 0.02, 0.12 |
| crush | 2020–2026 | 0.15, 0.36, 0.05 |

- **The energy legs are clearly I(1)** in 1986–2006. From 2005, RBOB is
  borderline.
- **Soybeans and meal reject a unit root at 5%**, even within 15-year
  eras. The full-sample rejection is fragile: it depends on starting in
  1972, below the 1973 spike, and from February 1973 the p-values are
  0.09 (soybeans) and 0.07 (meal). The rejection is also partly
  mechanical: the series is a rolled nearby price, and the roll pulls it
  back toward its mean in scarce and ample years. The returns a futures
  holder earns show no mean reversion
  ([COMMODITY_MEANREV](COMMODITY_MEANREV.md)).
- So for the crush, Johansen's rank is inflated: in 1975–1989, all three
  log prices test as stationary. The known-ratio margin is the cleaner
  test.

### The known-ratio margins

The p-value is ADF against a unit root. The half-life is in weeks.

| | sample | dollar margin: mean | p | half-life | log ratio: p | half-life |
|---|---|---|---|---|---|---|
| crush | 1972–2026 | $0.48/bu | 0.27 | 133 | 0.045 | 77 |
| crush | 1975–1989 | −$0.02 | 0.000 | 11 | 0.002 | 13 |
| crush | 1990–2005 | $0.49 | 0.001 | 18 | 0.001 | 19 |
| crush | 2006–2019 | $0.76 | 0.006 | 20 | 0.033 | 27 |
| crush | 2020–2026 | $1.35 | 0.042 | 13 | 0.032 | 11 |
| 3-2-1 crack, HU | 1986–2006 | $5.10/bbl | 0.000 | 18 | 0.000 | 6 |
| 3-2-1 crack, RBOB | 2005–2026 | $18.68 | 0.004 | 27 | 0.005 | 23 |
| 3-2-1 crack, RBOB | 2006–2012 | $15.02 | 0.47 | 41 | 0.13 | 21 |
| 3-2-1 crack, RBOB | 2013–2026 | $20.80 | 0.001 | 17 | 0.000 | 7 |

The component spreads (dollar and log ADF p):

| | sample | HO crack | gasoline crack | log(HO/CL) | log(gasoline/CL) | gasoline − HO |
|---|---|---|---|---|---|---|
| HU | 1986–2006 | 0.065 | 0.000 | 0.000 | 0.000 | 0.000 |
| RBOB | 2006–2012 | 0.74 | 0.088 | 0.51 | 0.024 | 0.002 |
| RBOB | 2013–2026 | 0.089 | 0.000 | 0.004 | 0.000 | 0.002 |

The crush oil share of product value is 0.38 on average. Its ADF p is
0.030 in 1975–1989 and 0.017 in 1990–2005, then 0.16–0.17 from 2006, with
the 2020–2026 mean up at 0.41.

### Johansen

Trace p-values for r = 0, 1, 2, then the VAR lag, the first vector
(normalized to −1 on the input) and the loadings α (t).

| | sample | trace p (r = 0, 1, 2) | first vector (dollars) | α (t): input, out 1, out 2 | LR physical vector p |
|---|---|---|---|---|---|
| crush | 1990–2005 | 0.002, 0.053, 0.076 | (−1, 0.77, 1.19) | 0.12 (3.1), 0.08 (2.7), 0.01 (0.6) | 0.030 |
| crush | 2006–2019 | 0.002, 0.26, 0.49 | (−1, 0.90, 1.19) | 0.18 (2.6), 0.13 (2.4), 0.00 (0.0) | 0.0005 |
| crush | 2020–2026 | 0.41, 0.83, 0.54 | | | |
| crack-hu | 1986–2006 | 0.000, 0.000, 0.86 | rank 2 | | |
| crack-xb | 2006–2012 | 0.009, 0.77, 0.80 | (−1, 6.6, −7.2) | | |
| crack-xb | 2013–2026 | 0.000, 0.088, 0.18 | (−1, −0.55, 1.50) | 0.02 (1.3), 0.06 (2.5), −0.07 (−3.0) | 0.000 |

## Findings

- **The crack spread is cointegrated, and the cracks are stationary.**
  - With unleaded gasoline (1986–2006), the 3-2-1 crack reverts with a
    half-life of 18 weeks in dollars and 6 in logs (p < 0.001).
  - Johansen finds rank 2. The gasoline crack, the log heating-oil crack
    and the gasoline − heating oil spread are each stationary. So every
    product is tied to crude, not just the 3-2-1 combination.
  - The physical 3-2-1 vector is rejected as *the* single vector. That test
    assumes rank 1, and with two relations it is not the right test.
- **Except in 2006–2012.** The RBOB crack is not stationary in that era
  (p 0.47), and neither is the heating-oil crack (p 0.74). Rolling windows
  stop rejecting from 2007–2011 to 2010–2014.
  - This is the WTI dislocation. Products priced off Brent while landlocked
    WTI fell up to $25 below it during the Cushing glut. So the margin
    measured against WTI wandered with the WTI–Brent spread, which
    [COMMODITY_PAIR](COMMODITY_PAIR.md) also found non-stationary.
  - The gasoline − heating oil spread stayed stationary (p 0.002).
  - From 2013, the crack reverts again (half-life 17 weeks; 7 in logs).
- **Dollar or log.** In the rolling windows from 2018–2022 to 2020–2024,
  the dollar crack does not reject, while the log ratio does. The 2022 diesel spike
  ($69/bbl heating-oil crack) shows that a margin in dollars scales with
  the price level. The ratio is the better-behaved form.
- **Crude does not correct; the products do.** In the error-correction
  regressions, crude's loading is insignificant (t 1.1–1.9). Heating oil
  and gasoline carry the adjustment (|t| 2.2–3.7). Crude is the world price,
  and refinery margins close through product prices.
- **The crush margin reverts within eras, but its level shifts.**
  - Within each era, the board crush is stationary, with a half-life of
    11–20 weeks.
  - Over 1972–2026 it is not (p 0.27). Its mean rose from about zero in
    1975–1989 to $0.49 in 1990–2005, $0.76 in 2006–2019 and $1.35 per
    bushel since 2020.
  - In logs the drift is smaller (the full-sample ratio has p 0.045). The
    2020s rise matches renewable-diesel demand for soybean oil: the oil
    share of product value moved up to 0.41 and stopped being stationary
    after 2006.
- **Soybeans and meal correct; soybean oil does not.** Oil's loading is
  zero in every era (t 0.0–0.6). Soybeans (t 2.6–4.1) and meal (t 2.4–4.7)
  close the gap. Soybean oil is priced by vegetable-oil and biofuel demand,
  and the crushers' bid for beans adjusts to it.
- **The physical crush vector is rejected after 1990** (p 0.03 in
  1990–2005, 0.0005 in 2006–2019). The estimated vector puts 0.77–0.90 on
  meal and 1.19 on oil, against 1 and 1. The board-crush yields (44 lb meal,
  11 lb oil) are a convention. Actual oil yields are closer to 11.5 lb
  per bushel, and premiums and transport also enter.
- **Rolling 5-year windows** reject a unit root in the crush margin in 28
  of 50 windows. The longest runs of rejections are in the windows covering
  1972–1984 and 2004–2017. The 1990s windows mostly do not reject: the margin was
  persistent then (half-life 10–30 weeks).
- **Caveats.**
  - Unit-root tests have low power against very persistent spreads, so not
    rejecting means "not shown", not "absent".
  - Before 1985, the crush margin reverts implausibly fast (half-life 1–2
    weeks in rolling windows). That may be early-data quality: the prices
    are sensible, but the meal and oil curves skip months.
  - The contract matching mixes delivery months at the November soybean
    roll (November beans against December products). The dummies absorb the
    mean difference, not a different dynamic.
  - These are in-sample tests. Using the margins for spread trading is a
    separate, out-of-sample question.

## References

- Dickey, D. A. and W. A. Fuller (1979). Distribution of the estimators for
  autoregressive time series with a unit root. *Journal of the American
  Statistical Association* 74, 427–431.
- Engle, R. F. and C. W. J. Granger (1987). Co-integration and error
  correction: representation, estimation, and testing. *Econometrica* 55,
  251–276.
- Johansen, S. (1991). Estimation and hypothesis testing of cointegration
  vectors in Gaussian vector autoregressive models. *Econometrica* 59,
  1551–1580.
- Osterwald-Lenum, M. (1992). A note with quantiles of the asymptotic
  distribution of the maximum likelihood cointegration rank test
  statistics. *Oxford Bulletin of Economics and Statistics* 54, 461–472.
- Simon, D. P. (1999). The soybean crush spread: empirical evidence and
  trading strategies. *Journal of Futures Markets* 19, 271–289.
- Girma, P. B. and A. S. Paulson (1999). Risk arbitrage opportunities in
  petroleum futures spreads. *Journal of Futures Markets* 19, 931–955.
