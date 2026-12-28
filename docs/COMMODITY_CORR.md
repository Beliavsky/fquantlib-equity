# Correlation of futures contracts by delivery month

The covariance of two futures contracts on the same commodity depends on
their volatilities (modeled in [COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md))
and on their correlation. `commodity_corr` asks whether the correlation of
adjacent contracts depends on their delivery months.

**The hypothesis.** Adjacent contracts on the same side of a seasonal
boundary should move together more than a pair that straddles it.
- **Natural gas:** storage withdrawals end in March and injections begin in
  April. A late-winter cold spell lifts March gas much more than April gas,
  and it may even lower April gas by leaving storage emptier. So Mar/Apr
  should be less correlated than Feb/Mar. October/November, where the
  heating season starts, should also be lower.
- **Grains:** the harvest separates old-crop and new-crop contracts. Corn
  Jul/Sep and Sep/Dec, soybeans Jul/Nov and wheat May/Jul (winter wheat is
  harvested in June and July) should be less correlated than pairs within a
  crop year.
- **Crude oil and the metals:** storage links every month smoothly, so there
  should be no such effect.

## Data

```
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\NG.csv c:\data\futures_panels\ng_adj13.txt --daily --tenors 1,2,3,4,5,6,7,8,9,10,11,12,13
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\C.csv c:\data\futures_panels\c_adj7.txt --daily --tenors 1,2,3,4,5,6,7
commodity_corr c:\data\futures_panels\ng_adj13.txt --adjacent 13 --vol ewma
commodity_corr c:\data\futures_panels\c_adj7.txt --adjacent 7 --vol ewma
```

The panels are Bloomberg-derived and stay outside the repository.
- **Tenors.** NG, CL and HO use the first 13 nearby contracts, and the
  grains and metals the first 7. That is about a year of contracts, so each
  delivery pair is seen in every calendar month, at different maturities.
  With only tenors 1–3, each pair would be seen in just two or three
  calendar months, and delivery pair and calendar date could not be told
  apart.
- **Pairs.** The pairs are adjacent tenors (1–2, 2–3, ...). A pair is kept
  only if its gap in months is the usual one for its nearer delivery month.
  This drops 0–3,000 pairs per commodity where a missing contract would
  otherwise pair contracts 6–12 months apart, mostly soybeans and wheat.
- **Returns.** Returns are those of `qf_level_vol`: same-contract daily log
  returns, dropping roll days and returns within a week of expiry.
- **Standardization.** Each return is divided by the RiskMetrics EWMA
  volatility (0.94) of its column (`--vol ewma`). The variance is floored at
  1/16 of the column median. This touches at most 0.2% of returns, and only
  in soybeans, wheat and gold, where stale far-contract prices collapse the
  EWMA.
- **Fitted volatility instead.** `--vol lv` divides by the level-volatility
  model (NAGARCH, calendar harmonics, delivery-month level terms) instead.
  For NG it gives the same pair levels within 0.15 in Fisher z.

## Model

The correlation of the standardized returns e₁ (the nearer contract) and e₂
is ρ = tanh z, with

    z = c + b_gap (T₂ − T₁) + b_τ log τ₁ + φ·dyn + calendar + delivery terms

The terms:
- **T₁, T₂** are the delivery times.
- **τ₁** is the nearer contract's years to expiry. Adjacent contracts
  decorrelate as the nearer one approaches expiry.
- **dyn** is the centered Fisher z of a pooled EWMA correlation of all pairs
  through the previous day (decay 0.99), a slow control for the correlation
  regime.

Four models are compared:
1. **base**;
2. **+ calendar seasonal**: H = 2 annual harmonics in the calendar date;
3. **+ delivery-pair level**: one intercept per nearer delivery month,
   replacing c and the gap term. The gap is fixed by the pair, so model 3
   absorbs any gap effect;
4. **+ delivery-pair seasonal**: each pair gets its own calendar harmonics.

**Estimation.**
- **Likelihood.** It is the bivariate standardized Student-t, with ν
  estimated. A date's pairs are treated as independent (composite
  likelihood), and inference is date-clustered: CLIC = −2 loglik + 2 p_eff,
  and Vuong z with Newey–West weights.
- **Starts.** Models 2–4 are fitted from a cold start and warm-started from
  the previous model, keeping the better fit.
- **Run time.** 5–15 minutes per commodity.

## Results

**Model comparison.** ΔCLIC is against the best model, and z is the Vuong
statistic against the previous model.

| | pairs | model 2 z | model 3 ΔCLIC | z | model 4 ΔCLIC | z |
|---|---|---|---|---|---|---|
| NG | 96,933 | 1.4 | 819 | 23.7 | 0 | 5.5 |
| C | 70,611 | 6.2 | 1,050 | 23.3 | 0 | 8.2 |
| HO | 107,253 | 1.6 | 148 | 15.7 | 0 | 2.3 |
| W | 64,650 | 0.8 | 357 | 14.7 | 0 | 5.2 |
| S | 68,754 | 5.0 | 730 | 3.4 | 0 | 5.9 |
| HG | 51,890 | 1.0 | 431 | 3.3 | 0 | 6.4 |
| CL | 114,573 | −0.2 | 110 | 2.2 | 0 | 2.3 |
| GC | 72,335 | 1.1 | 150 | 1.1 | 0 | 0.9 |

**Standardized correlation of adjacent contracts by pair.** These are
Pearson correlations of e₁ and e₂. In brackets is model 3's fit, averaged
over the pair's returns, which is robust to outliers through the t
likelihood.

| NG | Jan/Feb | Feb/Mar | **Mar/Apr** | Apr/May | May/Jun | Jun/Jul | Jul/Aug | Aug/Sep | Sep/Oct | **Oct/Nov** | **Nov/Dec** | Dec/Jan |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ρ | 0.991 | 0.989 | **0.963** | 0.989 | 0.994 | 0.996 | 0.996 | 0.996 | 0.995 | **0.989** | **0.987** | 0.994 |
| model 3 | 0.994 | 0.991 | **0.958** | 0.990 | 0.995 | 0.996 | 0.997 | 0.998 | 0.997 | **0.986** | **0.987** | 0.993 |

| corn | Mar/May | May/Jul | **Jul/Sep** | **Sep/Dec** | Dec/Mar |
|---|---|---|---|---|---|
| gap (months) | 2 | 2 | 2 | 3 | 3 |
| ρ | 0.988 | 0.988 | **0.943** | **0.961** | 0.989 |

| soybeans | Jan/Mar | Mar/May | May/Jul | **Jul/Nov** | Nov/Jan |
|---|---|---|---|---|---|
| gap (months) | 2 | 2 | 2 | 4 | 2 |
| model 3 | 0.987 | 0.988 | 0.990 | **0.906** | 0.990 |

| wheat | Mar/May | **May/Jul** | Jul/Sep | Sep/Dec | Dec/Mar |
|---|---|---|---|---|---|
| gap (months) | 2 | 2 | 2 | 3 | 3 |
| ρ | 0.967 | **0.935** | 0.978 | 0.973 | 0.973 |

| HO | Jan/Feb | Feb/Mar | Mar/Apr | Apr/May | May/Jun | Jun/Jul | Jul/Aug | Aug/Sep | Sep/Oct | Oct/Nov | Nov/Dec | Dec/Jan |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| model 3 | 0.998 | 0.997 | 0.997 | 0.997 | 0.997 | 0.998 | 0.999 | 0.999 | 0.999 | 0.999 | 0.999 | 0.999 |
| Fisher z | 4.24 | **4.01** | **3.93** | **3.92** | **4.02** | 4.29 | 4.44 | 4.58 | 4.61 | 4.58 | 4.50 | 4.45 |

For CL, every pair's model-3 correlation is 0.998, with Fisher z between
4.13 and 4.22.

**By calendar month (model 4).** These are the fitted correlations of the
straddling pairs by calendar month. For comparison, NG's other pairs are
0.99–1.00 in every month, and corn's within-crop-year pairs 0.98–0.99.

| | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NG Mar/Apr | 0.96 | 0.96 | 0.96 | 0.94 | 0.94 | 0.96 | 0.97 | 0.97 | 0.96 | 0.96 | 0.96 | 0.97 |
| NG Oct/Nov | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.98 | 0.97 | 0.98 | 0.99 | 0.99 | 0.99 |
| corn Jul/Sep | 0.95 | 0.95 | 0.95 | 0.95 | 0.94 | 0.92 | 0.93 | 0.95 | 0.96 | 0.96 | 0.96 | 0.95 |
| soybeans Jul/Nov | 0.91 | 0.91 | 0.91 | 0.89 | 0.90 | 0.89 | 0.90 | 0.92 | 0.93 | 0.93 | 0.92 | 0.91 |
| wheat May/Jul | 0.95 | 0.96 | 0.95 | 0.93 | 0.92 | 0.92 | 0.94 | 0.95 | 0.95 | 0.95 | 0.95 | 0.95 |

## Findings

- **Correlation does depend on the delivery months.** In NG, the grains and
  heating oil, pair levels improve on a common correlation by 148–1,050
  CLIC points, with z 15–24. A smooth calendar seasonal shared by all pairs
  explains almost none of it (z 0.8–1.6 for NG, HO and wheat).
- **Natural gas: Mar/Apr is the least correlated pair.** It is 0.963,
  against 0.989 for Feb/Mar and 0.996 in summer. Oct/Nov and Nov/Dec, at
  the start of the heating season, are next (0.987–0.989).
  - The difference matters for spreads. With equal volatilities, the spread
    variance is proportional to 1 − ρ, so the Mar/Apr spread is about 1.8
    times as volatile as Feb/Mar relative to the outright contracts.
  - It holds in every calendar month, and it is deepest in April–May
    (0.94). So it belongs to the delivery pair, not to the season in which
    it is traded.
- **Grains: correlation breaks at the harvest.**
  - **Corn.** Jul/Sep is 0.943 and Sep/Dec 0.961, against 0.988–0.989 for
    pairs within a crop year. The gap does not explain this: Dec/Mar has the
    same 3-month gap as Sep/Dec and is 0.989, and Jul/Sep has the same
    2-month gap as Mar/May. Jul/Sep is least correlated in June and July
    (0.92–0.93), during pollination.
  - **Soybeans.** Jul/Nov is 0.906 against 0.987–0.990. Its gap is longer
    (4 months against 2), but gold's 4-month Aug/Dec pair loses only 0.01
    to the gap.
  - **Wheat.** May/Jul, which straddles the June–July winter-wheat harvest,
    is the least correlated pair (0.935, against 0.967–0.978), and least so
    in April–June.
- **Heating oil: a small heating-season effect.** The pairs from February
    to June are less correlated (Fisher z 3.9–4.0 against 4.4–4.6 from July
    to January). That is 0.997 against 0.999 in correlation, small but
    significant.
- **Crude oil: no.** All pairs are at 0.998 (z 2.2 for the pair levels, a
  110 CLIC-point difference among 114,573 pairs).
- **Metals: only the gap.** Copper's Sep/Dec and Dec/Mar pairs, the two
  with a 3-month gap, are slightly lower. Gold's Aug/Dec (a 4-month gap) is
  0.976 against 0.983–0.989. The gold fits stop unconverged with ν ≈ 3,
  because adjacent gold contracts are almost perfectly correlated apart from
  bad prints.
- **Maturity and regime.** For the energies and copper, b_τ > 0: adjacent
  contracts are more correlated far from expiry. For the grains, b_τ < 0,
  because the nearby contracts of the same crop year move together. The
  pooled EWMA control has φ 0.74–1.35 everywhere, so the correlation level
  also moves slowly over time.
- **Caveats.**
  - In soybeans and wheat, standardized Pearson correlations of some pairs
    are below their raw correlations (soybeans Nov/Jan 0.88 against 0.98).
    The cause is a few cells with isolated extreme days (Nov/Jan in
    September at 0.57), which look like data errors. The t likelihood
    discounts them, so model 3's fits match the raw correlations.
  - The EWMA standardization is per column, so it carries one contract's
    volatility across a roll for a while. The `--vol lv` check for NG gives
    the same answer.
  - Composite likelihood treats the 6–12 pairs of a date as independent.
    The date-clustered statistics allow for their dependence.

## Tests

There is no unit test yet. The program reuses `qf_level_vol`'s returns and
volatility model, which `test_level_vol` covers.
