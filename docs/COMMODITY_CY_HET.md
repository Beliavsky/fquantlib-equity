# Heteroskedasticity of the convenience yield

[Back to features](FEATURES.md)

Liu and Tang (2011), "The stochastic behavior of commodity prices with
heteroskedasticity in the convenience yield" (SSRN 1108594), report that
the implied convenience yield is more volatile when it is high. They find
this for crude oil, copper, heating oil, gasoline, zinc and nickel, but not
for gold and silver, in daily data from January 2000 to February 2006. The
theory of storage predicts it: the convenience yield is a convex,
decreasing function of inventories, so when stocks are low a given
inventory shock moves it more. Their Section 2 tests are the first step of
their model, whose convenience yield has variance σ²(w + δ).

`commodity_cy_het` applies their tests to our futures panels, adds two
controls for volatility clustering, and extends the sample to 1973–2026.

## Method

- **Convenience yield.** For the front contract (tenor 1) and a later one,

      δ = r − (ln F₂ − ln F₁)/(τ₂ − τ₁)                  (their eq. 1)

  with r the continuously compounded 13-week T-bill rate and τ the years to
  each contract's last trading day. δ is in annualized decimals.
- **Second contract.** `--pairs 1:3,1:9,1:17` uses tenors as the paper does.
  `--gaps 2,8,16` instead takes, on each date, the contract whose maturity
  is closest to 2, 8 or 16 months after the front's, within max(1, g/4)
  months. The gaps reproduce the paper's monthly spacing (1:3, 1:9 and 1:17
  are 2, 8 and 16 months apart) on markets whose listed months are not
  monthly, such as copper before 2007 and the grains. All results below use
  `--gaps`.
- **Changes.** y_t = δ_t − δ_{t−1} on consecutive trading days, used only
  when both days price the same two contracts. Roll days are dropped
  (`--keep-rolls` keeps them).
- **Their tests**, with x_t = δ_{t−1}:
  - (2) y = a + βx + e;
  - (3) Breusch–Pagan: e² = a + b x;
  - (4) Glejser: |e| = c + d x;
  - (5) "GARCH11": h from a Gaussian GARCH(1,1) of e, then h = e₀ + f x.

  t statistics are Newey–West with floor(4(N/100)^(2/9)) lags (6 for six
  years of daily data, 9–10 for the full samples).
- **Added controls.**
  - **b|v and d|v** repeat (3) and (4) with the previous day's EWMA variance
    of e (λ = 0.94) as a second regressor (its square root for the
    Glejser test). Without it, a high δ can stand in for recent volatility:
    `commodity_level_vol` found that most of the price-level effect on
    futures volatility was volatility clustering.
  - **GARCH-X**: h_t = ω e^{γ z_t} + α e²_{t−1} + β h_{t−1}, with z the
    standardized δ_{t−1}, by Gaussian QML. γ is the change in log intercept
    per standard deviation of δ, with a sandwich t; LR is against γ = 0.
- **Shape.** Q1/Q3 and Q5/Q3 are the mean e² when δ_{t−1} is in its bottom
  and top quintiles, over the mean in the middle quintile. The paper's
  linear variance predicts Q1/Q3 < 1 < Q5/Q3; a V shape gives both above 1.

```
python tools/futures_panel.py c:\python\liquids\contracts\unadjusted\CL.csv c:\data\futures_panels\cl_cy.txt --tenors 1,2,...,18 --daily --rates c:\data\futures_panels\irx.csv
commodity_cy_het cl_cy.txt hg_cy.txt --start 2000-01-01 --end 2006-02-28 --gaps 2,8,16
```

The panels come from licensed data and stay outside the repository. The
three samples of the 14 panels run in about a minute.

## The paper's sample, January 2000 to February 2006

Their Table 1 against ours (slope, Newey–West t):

| | gap | paper b | ours b | paper d | ours d | paper f | ours f |
|---|---|---|---|---|---|---|---|
| CL | 2 | 0.0021 (1.9) | 0.0013 (1.8) | 0.0217 (4.1) | 0.0212 (4.1) | 0.0012 (5.6) | 0.0014 (2.3) |
| CL | 8 | 0.00063 (4.3) | 0.00055 (4.0) | 0.0167 (6.0) | 0.0160 (5.2) | 0.00035 (7.3) | 0.00039 (3.6) |
| CL | 16 | 0.00034 (4.4) | 0.00030 (3.6) | 0.0141 (5.8) | 0.0130 (4.7) | 0.00019 (7.7) | 0.00020 (3.6) |
| HG | 2 | 0.0079 (3.3) | 0.00047 (4.3) | 0.078 (7.8) | 0.023 (7.6) | 0.0058 (16.8) | 0.00044 (5.3) |
| HG | 8 | 0.00058 (4.6) | 0.00026 (4.5) | 0.026 (11.1) | 0.017 (8.1) | 0.00054 (18.8) | 0.00024 (8.3) |
| HG | 16 | 0.00031 (5.4) | 0.00019 (5.3) | 0.020 (11.3) | 0.015 (8.8) | 0.00029 (18.9) | 0.00019 (9.2) |
| HO | 8 | 0.002 (7.1) | 0.0011 (5.4) | 0.024 (11.5) | 0.023 (7.4) | 0.0018 (6.0) | 0.00074 (7.4) |
| gasoline | 8 | 0.00035 (2.0) | 0.00031 (2.4) | 0.008 (3.7) | 0.0065 (3.0) | 0.00048 (3.7) | 0.00018 (2.5) |

- **Crude oil, heating oil and unleaded gasoline replicate.** For crude
  oil the Glejser slopes are within 2–8% of theirs, and the Breusch–Pagan
  and GARCH11 slopes within 15% at 8 and 16 months; at 2 months the
  Breusch–Pagan slope is 40% lower. For heating oil and gasoline the
  Glejser slopes are within 20% and the others within a factor of 2.5. The
  signs and significance match throughout. Their GARCH11 t statistics are about twice ours, probably
  because they used fewer Newey–West lags on h, which is very persistent.
- **Copper replicates in sign and significance**, with smaller slopes:
  45–75% of theirs at 8 and 16 months, and a third to a seventeenth at 2
  months.
  Their 1:3 copper pair may not be two months apart.
- **The controls halve the slopes but leave them significant** at 8 and 16
  months:

  | 2000–2006 | gap | b\|v (t) | d\|v (t) | GARCH-X γ (t) | Q1/Q3 | Q5/Q3 |
  |---|---|---|---|---|---|---|
  | CL | 8 | 0.00032 (2.6) | 0.0081 (3.1) | 0.60 (3.8) | 0.89 | 2.06 |
  | HG | 8 | 0.00012 (2.9) | 0.0057 (2.6) | 0.82 (4.6) | 0.20 | 3.82 |
  | HO | 8 | 0.00071 (4.5) | 0.0142 (5.4) | 0.66 (6.8) | 0.55 | 2.32 |
  | gasoline | 8 | 0.00021 (1.7) | 0.0043 (2.3) | 0.24 (2.1) | 1.07 | 1.48 |

  In this sample the variance rises with δ, as their model has it: the top
  quintile has 1.5–3.8 times the middle's variance, and for copper the
  bottom has a fifth.
- **Precious metals.** They find no effect for gold and silver, with
  negative Glejser and GARCH11 slopes for the 1:3 pair. We find positive
  Breusch–Pagan and Glejser slopes at 8 and 16 months (t 2.6–6.5), but the
  EWMA control removes them (t 0.6–1.9). Gold and silver convenience yields
  are lease rates of 0–1%, with a standard deviation of about 1% a year, so
  near-expiry noise dominates the 2-month pair. Their GARCH-X fits are
  unreliable: the LR statistic exceeds 1,000 for gold at 2 months, and over
  the full sample its sandwich t is not finite.

## The full sample, 1973–2026, and since March 2006

Breusch–Pagan b with its t, then the t statistics of the controlled tests,
and the shape, for the 8-month gap:

| | full: b (t) | b\|v t | d\|v t | γ t | Q1/Q3 | Q5/Q3 | since 2006-03: b (t) | b\|v t | d\|v t | γ t | Q1/Q3 | Q5/Q3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| WTI (CL) | −0.0049 (−1.4) | −1.5 | −1.2 | 4.1 | 6.19 | 2.93 | −0.0126 (−1.8) | −2.0 | −3.1 | 1.9 | 31.1 | 2.81 |
| Brent (CO) | −0.0011 (−1.6) | −1.4 | −0.6 | 6.0 | 5.31 | 3.52 | −0.0028 (−2.2) | −1.8 | −2.6 | 0.8 | 11.8 | 2.74 |
| heating oil | 0.0008 (3.2) | 2.2 | 3.4 | 11.1 | 2.28 | 6.40 | 0.0007 (1.0) | 0.6 | 0.5 | 8.5 | 7.08 | 13.0 |
| RBOB (from 2005) | −0.0007 (−1.8) | −1.6 | −0.9 | −1.7 | 2.81 | 0.97 | −0.0007 (−1.8) | −1.6 | −0.9 | −1.6 | 2.89 | 0.99 |
| natural gas | 0.0012 (3.7) | 2.9 | 2.8 | 6.9 | 2.16 | 4.01 | 0.0005 (1.1) | 0.6 | 0.1 | −2.2 | 3.15 | 3.57 |
| copper | 0.0008 (6.6) | 1.2 | 4.1 | 12.3 | 0.34 | 13.7 | 0.0003 (4.2) | 3.0 | 3.3 | 8.3 | 0.90 | 7.62 |
| platinum | 0.0003 (2.6) | −0.1 | −0.2 | 9.2 | 0.91 | 2.35 | 0.0001 (3.8) | 1.1 | 1.8 | 0.1 | 3.58 | 8.17 |
| palladium | 0.0009 (2.5) | 1.7 | 2.4 | 6.7 | 0.85 | 7.19 | 0.0003 (2.4) | 2.0 | 2.5 | 4.9 | 3.50 | 10.6 |
| gold | 0.0000 (0.1) | 0.5 | 0.9 | −5.2 | 10.3 | 8.11 | −0.0001 (−3.5) | −2.2 | −3.0 | −2.9 | 5.55 | 1.80 |
| silver | −0.024 (−0.9) | −1.0 | −0.3 | −14.7 | 33.7 | 24.1 | 0.0000 (1.5) | 0.0 | 0.1 | −1.4 | 1.96 | 2.19 |
| corn | 0.0005 (8.0) | 4.2 | 8.2 | 7.6 | 0.62 | 3.13 | 0.0006 (5.6) | 2.7 | 5.8 | 8.3 | 0.70 | 4.64 |
| soybeans | 0.0011 (6.0) | 5.1 | 12.0 | 26.1 | 0.43 | 4.98 | 0.0004 (11.7) | 6.1 | 7.6 | 13.5 | 0.33 | 2.97 |
| wheat | 0.0008 (5.7) | 3.5 | 6.7 | 9.4 | 0.86 | 4.24 | 0.0014 (2.5) | 2.6 | 3.6 | −0.4 | 1.51 | 6.66 |

The 2- and 16-month gaps tell the same story. The full output is printed by
the commands above.

- **The grains and copper show the effect most clearly.** For corn,
  soybeans and wheat every linear test is positive and significant in both
  periods, with the EWMA control too (t 2.6–12), and the variance rises
  steadily from the bottom quintile to the top. GARCH-X agrees, except for
  wheat since 2006. Copper's Glejser and
  GARCH-X slopes survive the control in both periods, with the top quintile
  8–14 times as volatile as the middle. These are the markets where
  inventories are known to bind: a pre-harvest inverted grain spread, or a
  copper squeeze.
- **Crude oil reverses after 2006.** For WTI and Brent the linear slopes
  turn negative (Glejser t −2.8 to −3.8). For WTI in 2006–2019 the
  Breusch–Pagan t is −3.9 to −5.4, so it is not just April 2020. The variance is V-shaped: the
  bottom quintile, deep contango, is the most volatile (Q1/Q3 of 12–31 at 8
  months and 166 for WTI at 2 months), and the top is next (1.9–6). Full
  storage in 2008–09, 2015–16 and 2020 made contango the volatile state,
  which a variance linear in δ cannot produce (Kogan, Livdan and Yaron 2009
  derive the V shape). The paper's 2000–2006 window had less contango, and
  shallower (see below).
  GARCH-X still gives a positive γ for WTI (t 4.1 over the full sample, 6.2
  at 2 months since 2006): once the contango episodes' variance is carried
  by the GARCH terms, the intercept still rises with δ.
- **Heating oil** keeps the positive effect over the full sample (control t
  2.2–3.4) but loses it in the linear tests after 2006, where it is
  V-shaped too (Q1/Q3 7, Q5/Q3 13). Only GARCH-X stays significant. RBOB
  (since 2005) shows no effect.
- **Natural gas** is positive over the full sample and insignificant since
  2006; its δ is dominated by the winter–summer seasonal.
- **Precious metals.** Gold turns negative since 2006. Silver's linear
  tests are insignificant once the EWMA is controlled for, and its GARCH-X
  γ is significantly negative over the full sample. As in the paper, the
  effect belongs to industrial commodities. Platinum and palladium sit in
  between, and their 16-month pairs have few dates.

## Implications for the model

- The model's variance σ²(w + δ) fits copper, the grains and, before 2006,
  the oil complex.
- For crude oil since 2006 it does not: a fit would either push w up
  (homoskedastic) or let deep contango hit the boundary δ > −w. In
  2000–2006 the WTI δ was negative on 28% of days at 2 months and 14% at 8
  months, with lows of −0.30 and −0.10 a year. In 2006–2019 it was negative
  on 71% and 64% of days, with lows of −1.26 and −0.50 in early 2009, and
  on 21 April 2020 it reached −3.7 and −1.3.
- The next step, the Liu–Tang model itself, should therefore be fitted to
  CL and HG in 2000–2006 to compare with their Table 3, then to copper and
  the grains over longer samples, with CL since 2006 as a test of the
  specification.

## Caveats

- **Grain seasonality.** Grain convenience yields depend on the crop year:
  at 2 months the pair often spans old and new crop. The high-δ state is the
  inverted pre-harvest spread, which is the storage story, but it also
  recurs every year, so part of the effect may be calendar.
  Deseasonalizing δ is a possible extension.
- **Front contract near expiry.** Tenor 1 is the nearest unexpired
  contract, as in the paper; its last days are thin. `--min-tau` drops dates
  with less than a given time to expiry.
- **The rate.** δ includes the 13-week bill rate, so its changes include
  rate changes; these are small next to slope changes (`--no-rate` sets
  r = 0).
- **Gaussian QML.** GARCH-X is fitted by Gaussian QML, so the LR statistic
  is not χ² under fat tails; the sandwich t carries the inference.

## References

- Breusch, T. S. and A. R. Pagan (1979). A simple test for
  heteroscedasticity and random coefficient variation. *Econometrica* 47,
  1287–1294.
- Glejser, H. (1969). A new test for heteroskedasticity. *Journal of the
  American Statistical Association* 64, 316–323.
- Kogan, L., D. Livdan and A. Yaron (2009). Oil futures prices in a
  production economy with investment constraints. *Journal of Finance* 64,
  1345–1375.
- Liu, P. and K. Tang (2011). The stochastic behavior of commodity prices
  with heteroskedasticity in the convenience yield. *Journal of Empirical
  Finance* 18, 211–224. SSRN 1108594.
- Newey, W. K. and K. D. West (1987). A simple, positive semi-definite,
  heteroskedasticity and autocorrelation consistent covariance matrix.
  *Econometrica* 55, 703–708.
