# Does 15-minute intraday data predict futures volatility?

[Back to features](FEATURES.md)

Realized variance from intraday returns measures a day's variance far more
precisely than the squared daily return (Andersen, Bollerslev, Diebold and
Labys 2003). The daily range is a cheaper middle ground: it uses the
session's open, high, low and close. This study asks two questions:
- How much do 15-minute bars add to forecasts of a futures market's
  volatility beyond daily closes and ranges?
- Which intraday measures matter: realized variance, semivariances,
  bipower variation and jumps, or quarticity?

`tools/kibot_rv.py` builds daily realized measures from Kibot 15-minute bars;
`intraday_rv` fits the models.

## Data

- **Source.** Kibot 15-minute bars of individual futures contracts, in ET,
  stamped with the bar's start. The data are licensed. The daily files are
  written to `c:\data\kibot_rv` and stay out of the repository.
- **Markets.** Eleven, 2010-01-04 to 2024-12-06, 3,760–3,860 returns each:
  - WTI crude (CL), heating oil (HO), natural gas (NG);
  - copper (HG), gold (GC);
  - corn (C), wheat (W), soybeans (S);
  - E-mini S&P 500 (ES), 10-year Treasury note (TY), euro (EU).
- **Sessions and contracts.**
  - A bar at or after 18:00 belongs to the next day's Globex session.
  - Each date uses the contract with the largest volume on the previous
    date. The choice is limited to the three nearest deliveries, because
    Kibot's CLZ22 file holds another market's prices in early 2015.
  - The day's bar returns run from the previous session's last close in the
    same contract, so they sum to the daily return y_t and contain no roll
    jump.
- **Measures**, from the day's n bar returns r_i, the first (gap) return
  included:
  - rv = Σ r²;
  - bipower variation bv = (π/2) n/(n − 1) Σ |r_i||r_{i−1}|, which is robust
    to jumps;
  - semivariances rsn and rsp, the sums of r² over negative and positive
    returns;
  - realized quarticity rq = (n/3) Σ r⁴.
- **The daily range proxy q** is the squared gap from the previous close to
  the open plus Parkinson's estimator from the session high and low.

```
python tools/kibot_rv.py CL HO NG HG GC C W S ES TY EU
fpm run --profile release intraday_rv -- c:\data\kibot_rv\CL.csv
```

Each market takes about a minute to prepare and a few seconds to fit.

## Models

Predictors of date t use dates up to t − 1. HAR terms (Corsi 2009) are the
logs of the previous day's value and of the means over the previous 5 and
22 dates.

**Part A: the daily return.**
- y_t has Student-t errors with variance h, and log h is linear in the
  centered predictors, as in [RELATED_COMMODITY_VOL](RELATED_COMMODITY_VOL.md).
  The target is the daily return itself, which favors no measure.
- The predictor sets are:
  - **daily data only:** EWMAs (decays estimated) of y², of q, and of both;
    HAR in q;
  - **intraday:**
    - EWMA of rv;
    - HAR-RV;
    - HAR-RV plus the daily EWMAs or HAR in q;
    - HAR-RS, with the previous day's rv split into rsn and rsp (Patton and
      Sheppard 2015);
    - HAR-CJ, with bipower HAR terms plus the jump share
      max(rv − bv, 0)/rv (Andersen, Bollerslev and Diebold 2007);
    - HARQ, where the daily loading changes with the measurement-error
      proxy ½ log rq − log rv (Bollerslev, Patton and Quaedvlieg 2016).

**Part B: realized variance itself.** OLS of log(mean rv over t … t+H−1),
for H = 1, 5 and 22, on HAR sets, with R² and Newey–West t statistics.

## Results

**Part A.** Log-likelihood relative to the best daily-data model, which is
EWMA y² + q for most markets and HAR in q for NG and TY. Best model by AIC:

| | close EWMA | rv EWMA | HAR-RV | best model | its gain |
|---|---|---|---|---|---|
| CL | −45.2 | +20.4 | +19.8 | HAR-RS | +27.8 |
| HO | −54.7 | +14.0 | +15.4 | HAR-RS | +20.3 |
| NG | −36.6 | −10.8 | −5.0 | HAR-CJ | +17.2 |
| HG | −23.2 | +15.0 | +16.9 | HARQ | +19.9 |
| GC | −15.5 | +15.6 | +17.5 | HAR-RV + HAR q | +33.4 |
| C | −22.7 | −3.6 | +1.6 | HAR-CJ | +9.7 |
| W | −11.3 | −3.9 | −4.2 | EWMA y² + q + rv | +5.1 |
| S | −19.6 | −3.3 | −3.0 | HAR-CJ | +8.8 |
| ES | −102.2 | +60.2 | +56.6 | HAR-CJ | +67.8 |
| TY | −32.7 | +7.8 | +15.3 | HAR-CJ | +23.3 |
| EU | −14.3 | +12.6 | +20.1 | HAR-RV + EWMA y² + q | +30.7 |

Loadings on the components (t):

| | jump share (HAR-CJ) | rsn_d | rsp_d | rv_d × quarticity (HARQ) |
|---|---|---|---|---|
| CL | 0.51 (2.4) | 0.25 (5.1) | −0.07 (−1.3) | −0.13 (−2.5) |
| HO | 0.24 (1.0) | 0.25 (4.9) | −0.02 (−0.3) | −0.07 (−1.5) |
| NG | −0.36 (−2.4) | −0.04 (−0.8) | 0.01 (0.3) | −0.30 (−4.6) |
| HG | 0.12 (0.6) | 0.14 (3.1) | 0.09 (1.7) | −0.17 (−2.4) |
| GC | −0.09 (−0.4) | 0.14 (2.6) | −0.03 (−0.5) | −0.18 (−2.7) |
| C | 0.39 (2.4) | 0.24 (5.2) | 0.04 (0.9) | −0.03 (−0.5) |
| W | 0.18 (1.1) | 0.01 (0.2) | 0.15 (3.4) | −0.13 (−3.0) |
| S | −0.11 (−0.7) | 0.11 (2.1) | 0.05 (1.1) | −0.24 (−2.9) |
| ES | 0.06 (0.3) | 0.43 (9.0) | 0.07 (1.3) | −0.01 (−0.3) |
| TY | −0.17 (−0.9) | 0.16 (3.3) | 0.05 (1.0) | −0.10 (−2.3) |
| EU | 0.20 (1.0) | 0.08 (1.7) | 0.17 (3.4) | −0.01 (−0.1) |

**Part B.** R² of log realized variance:

| | H = 1: HAR q | HAR-RV | HAR-RV + q | HAR-CJ | H = 22: HAR q | HAR-RV | HAR-RV + q | HAR-CJ |
|---|---|---|---|---|---|---|---|---|
| CL | 0.700 | 0.701 | 0.711 | 0.706 | 0.655 | 0.681 | 0.686 | 0.684 |
| HO | 0.702 | 0.716 | 0.721 | 0.719 | 0.698 | 0.733 | 0.735 | 0.740 |
| NG | 0.631 | 0.617 | 0.634 | 0.642 | 0.714 | 0.705 | 0.721 | 0.732 |
| HG | 0.510 | 0.538 | 0.543 | 0.543 | 0.462 | 0.505 | 0.506 | 0.513 |
| GC | 0.424 | 0.442 | 0.448 | 0.448 | 0.436 | 0.490 | 0.509 | 0.488 |
| C | 0.452 | 0.439 | 0.458 | 0.451 | 0.503 | 0.487 | 0.506 | 0.509 |
| W | 0.450 | 0.442 | 0.458 | 0.441 | 0.546 | 0.526 | 0.550 | 0.521 |
| S | 0.387 | 0.385 | 0.398 | 0.400 | 0.441 | 0.436 | 0.450 | 0.461 |
| ES | 0.629 | 0.654 | 0.657 | 0.660 | 0.461 | 0.470 | 0.473 | 0.473 |
| TY | 0.494 | 0.488 | 0.501 | 0.507 | 0.506 | 0.531 | 0.534 | 0.546 |
| EU | 0.561 | 0.569 | 0.573 | 0.576 | 0.662 | 0.669 | 0.676 | 0.679 |

HAR in squared returns alone reaches R² 0.33–0.61 at H = 1, well below
both.

**Findings.**
- **Most of the gain over closes comes from the daily range.** Squared
  closes alone are worst everywhere, by 11–102 log-likelihood points
  against the best daily model. The range captures most of what intraday
  data offer.
- **15-minute bars add 5–68 points beyond the range in every market.** The
  gain depends on the market:
  - **Large where trading is continuous and deep:** ES gains 68 points,
    the euro, gold and CL 28–33, and HO, NG, copper and TY 17–23.
  - **Small for grains:** corn, wheat and soybeans gain 5–10, and plain
    rv does no better than the range there.
    - Grains trade thinly overnight and stop between sessions, so many of
      their 15-minute returns are noise or gaps. Mean bv/rv is 0.74–0.79
      against 0.81–0.90 elsewhere.
- **The best intraday measure depends on the market.**
  - **Jump-robust bipower variation (HAR-CJ)** is best for NG, the grains,
    ES and TY. Most of its gain comes from replacing rv by bv in the HAR
    terms, not from the jump term:
    - NG's jump share loads negatively (t −2.4): its jumps do not persist.
    - CL's and corn's jump share loads positively (t 2.4).
  - **Negative semivariance** carries the information in energy, metals,
    corn, soybeans, ES and TY (rsn 0.11–0.43, t 2.1–9.0); positive
    semivariance adds nothing. This is the intraday leverage effect, and it
    is largest for ES.
    - Wheat and the euro are the exceptions, where positive semivariance
      loads instead (t 3.4).
  - **HARQ's attenuation** is negative in all eleven markets and
    significant in seven (t −2.3 to −4.6): noisily measured days get less
    weight. It is best for copper.
- **Combinations win in gold and the euro.** HAR-RV plus the range HAR or
  daily EWMAs gains 31–33 points: the range and rv are measured from
  different prices (session extremes against bar closes), so their errors
  partly cancel.
- **For realized variance itself the differences are small.**
  - At H = 1, HAR-RV's R² exceeds HAR in q by at most 0.028 (copper), and
    falls short of it for NG, the grains and TY.
  - The better of HAR-RV + q and HAR-CJ beats HAR-RV by 0.005–0.025.
  - At H = 22 the intraday measures gain more (gold +0.05, HO +0.04).
- **Caveats.**
  - These are in-sample fits.
  - 15 minutes is a coarse grid. A 5-minute grid would cut the measurement
    error of rv by about √3 but adds microstructure noise, and Kibot's thin
    contracts have empty bars.
  - The daily return here runs close to close at the last bar of the
    session, not settlement to settlement as in the Bloomberg studies.

## References

- Andersen, T. G., T. Bollerslev and F. X. Diebold (2007), Roughing it up:
  including jump components in the measurement, modeling and forecasting of
  return volatility, Review of Economics and Statistics 89, 701–720.
- Andersen, T. G., T. Bollerslev, F. X. Diebold and P. Labys (2003), Modeling
  and forecasting realized volatility, Econometrica 71, 579–625.
- Bollerslev, T., A. J. Patton and R. Quaedvlieg (2016), Exploiting the
  errors: a simple approach for improved volatility forecasting, Journal of
  Econometrics 192, 1–18.
- Corsi, F. (2009), A simple approximate long-memory model of realized
  volatility, Journal of Financial Econometrics 7, 174–196.
- Patton, A. J. and K. Sheppard (2015), Good volatility, bad volatility:
  signed jumps and the persistence of volatility, Review of Economics and
  Statistics 97, 683–697.
