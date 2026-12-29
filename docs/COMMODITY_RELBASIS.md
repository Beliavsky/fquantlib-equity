# Relative basis and commodity futures returns

Gu, Kang, Lou and Tang (2024), "Relative Basis and the Expected Returns of
Commodity Futures" (SSRN 3404561), propose a better proxy for the
convenience yield. The usual one is the front slope of the futures curve,
the *traditional basis*:

    TradtBasis = (ln F1 − ln F2)/(T2 − T1)

Storage and financing costs are part of that slope. They differ a lot
across commodities but move slowly, while inventory shocks are
short-lived. Subtracting the next slope out removes the slow part:

    RelatBasis = TradtBasis − (ln F2 − ln F3)/(T3 − T2)

Relative basis is a discrete curvature of the front of the curve. The
paper's results on 24 CME-group commodities, 1979–2019:
- relative basis is much less persistent than traditional basis
  (autocorrelation 0.34 against 0.68);
- it forecasts next-month returns in Fama–MacBeth regressions
  (coefficient 0.019, t 3.4), and traditional basis loses its power once
  relative basis and momentum are controlled for;
- the top-minus-bottom tercile of relative basis earns 81 bp a month
  (t 4.0), with an alpha of 63–69 bp against the market, momentum, basis
  momentum and the traditional-basis portfolio;
- *residual basis*, the part of traditional basis orthogonal to relative
  basis, does not forecast.

`commodity_relbasis` applies the published rule to our panels.

## Method

```
commodity_relbasis bo_daily.txt c_daily.txt cl_daily.txt co_daily.txt gc_daily.txt hg_daily.txt ho_daily.txt
    hu_daily.txt@2005-09-30 ng_daily.txt s_daily.txt sm_daily.txt w_daily.txt xb_daily.txt
    --start 1979-01 --end 2019-12 [--deseason]
```

The inputs are the 13 daily panels in `c:\data\futures_panels`
(Bloomberg, kept outside the repository):
- grains: corn, wheat, soybeans, meal, soybean oil;
- energy: WTI, Brent, heating oil, natural gas, unleaded gasoline until
  September 2005 (`@2005-09-30`), then RBOB;
- metals: gold, copper.

There are 6 markets until 1983, 10 from 1990 and 12 from 2005. The paper
also has livestock, softs and more metals, which we don't have as curves.

The construction follows the paper:
- **Month ends.** Each month's last date with the first three contracts
  priced.
- **The three contracts.** F1, F2 and F3 are the panel's first three
  columns. The panels roll out of a contract before its delivery period,
  so for the grains F1 is never in delivery.
- **Residual basis.** The intercept plus residual of each month's
  cross-sectional regression of traditional on relative basis.
- **Returns.** The return of month t+1 is that of the nearest contract
  still listed at the end of month t+1: the paper's "nearest contract that
  does not expire in month t+1", with the panel's roll as expiry. It is a
  simple return, F(t+1)/F(t) − 1. The next-quarter return compounds months
  t+1 to t+3 of this rolled position.
- **Momentum.** The 12-month compounded return of the rolled position.
- **Basis momentum.** Momentum minus that of the next deferred contract
  (Boons and Prado 2019).

The output follows the paper's tables:
1. by-commodity summaries, cross-sectional correlations and
   autocorrelations (their Table 1);
2. Fama–MacBeth regressions with momentum and basis momentum (Table 3);
3. equal-weighted tercile portfolios (Table 4);
4. alphas of the long-short portfolios (Table 5).

All t statistics are Newey–West with 12 lags, as in the paper. A
cross-section needs at least 6 commodities, and a regression two more
commodities than coefficients.

We add two diagnostics:
- the P3−P1 spread of each single month t+1 to t+6 after formation;
- `--deseason`, which subtracts each commodity's calendar-month mean from
  both bases. This removes the part of the curve's shape fixed in advance
  by the delivery calendar. It uses in-sample means, so it is not a
  tradable rule.

Not reproduced: smoothed hedging pressure (CFTC positions), the inventory
tests and the financial-futures placebo.

## Results

### The basis measures

Relative basis is as fast-moving as the paper says. In the pooled
within-commodity autocorrelations, 1979–2019:

| lag | 1 | 2 | 3 | 6 |
|---|---|---|---|---|
| relative basis | 0.14 | −0.04 | −0.11 | −0.16 |
| traditional basis | 0.58 | 0.29 | 0.13 | −0.01 |
| residual basis | 0.55 | 0.35 | 0.23 | 0.12 |

The average cross-sectional correlation of relative with traditional
basis is 0.40 (paper 0.52). It is 0.20 with basis momentum and 0.08 with
momentum.

**Much of relative basis is the delivery calendar.** Calendar-month
dummies explain this share of each commodity's relative-basis variance:

| | gold, copper, WTI, Brent | heating oil | natural gas | grains | unleaded | RBOB |
|---|---|---|---|---|---|---|
| seasonal R² | 0.03–0.04 | 0.30 | 0.40 | 0.14–0.40 | 0.44 | 0.85 |

Where contracts are unevenly spaced (the grains) or demand is seasonal
(the fuels and gas), the curvature of the front three contracts changes
predictably with the calendar.

### Return predictability, 1979–2019

| | relative basis | traditional basis | residual basis |
|---|---|---|---|
| Fama–MacBeth, alone: coef (t) | 0.009 (0.6) | 0.018 (1.5) | 0.039 (3.0) |
| with momentum and basis momentum | −0.029 (−1.2) | 0.012 (0.7) | 0.051 (2.8) |
| P3−P1, next month, % | 0.24 (t 0.8) | 0.67 (2.4) | 0.79 (2.9) |
| P3−P1, next quarter, % | 1.68 (2.7) | 1.98 (2.5) | 1.13 (1.6) |
| P3−P1 alpha (market, momentum, basis momentum), % a month | 0.19 (0.6) | 0.11 (0.4) | 0.20 (0.8) |

**The paper's result does not replicate on our markets.**
- Relative basis does not forecast next-month returns, alone or with
  controls.
- Its tercile spread is 24 bp a month (t 0.8), against 81 bp (t 4.0) in
  the paper.
- The slow part of the basis does the forecasting here, the reverse of the
  paper. Residual basis is significant in Fama–MacBeth regressions and
  stays so with the controls.
- In the horse race with traditional basis (column 8 of Table 3),
  relative basis gets a significantly *negative* coefficient (−0.075,
  t −3.1).
- No long-short portfolio has a significant alpha once momentum and basis
  momentum are controlled for. The traditional- and residual-basis
  spreads load on momentum (0.36–0.38, t 5–6.5).

**Relative basis forecasts months 2 and 3, mostly through the calendar.**
The quarterly relative-basis spread is significant even though the
first month is not. The single-month spreads, 1979–2019, % (t):

| month after formation | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| relative basis | 0.24 (0.8) | 0.65 (2.5) | 0.77 (3.1) | 0.50 (1.8) | 0.26 (0.9) | 0.89 (3.6) |
| same, `--deseason` | 0.10 (0.3) | 0.32 (1.2) | 0.57 (2.0) | 0.45 (1.6) | −0.13 (−0.4) | 0.47 (1.6) |
| traditional basis | 0.67 (2.4) | 0.46 (1.4) | 0.76 (2.5) | 0.38 (1.3) | 0.38 (1.3) | 0.62 (2.0) |

The significant month-6 spread points to the seasonal. With each
commodity's calendar-month means removed, half of the month-2 and month-6
spreads goes and only month 3 stays borderline (t 2.0). Traditional
basis is unaffected (0.78, t 2.4 in month 1).

### Subperiods

P3−P1 spreads in % a month, with Newey–West t:

| period | relative basis: next month | relative basis: next quarter | traditional basis: next month | traditional basis: next quarter |
|---|---|---|---|---|
| 1979–1999 (6–10 markets) | 0.32 (1.0) | 1.08 (1.3) | 0.56 (1.6) | 0.87 (0.8) |
| 2000–2019 | 0.16 (0.3) | 2.31 (2.6) | 0.79 (1.8) | 3.14 (3.3) |
| 1990-04 to 2019 (10+ markets) | 0.48 (1.3) | 2.64 (4.0) | 0.77 (2.3) | 2.80 (3.2) |
| 2020–2025 (after the paper) | 0.21 (0.3) | 0.53 (0.3) | −0.58 (−0.6) | 1.12 (0.6) |

Its alpha is 0.54% a month (t 1.5) for 1990–2019. No subperiod gives
relative basis a significant next-month spread or Fama–MacBeth
coefficient. After 2019 none of the bases forecasts, though six years is
short.

### A larger cross-section

The five-contract panels built for
[basis-momentum](COMMODITY_BASIS_MOMENTUM.md) (`*_adj5.txt`) add more
markets:
- KC wheat, silver, platinum, palladium, live and feeder cattle and lean
  hogs. With the earlier markets except Brent these make 19 CME-group
  commodities, the paper's exchanges (with unleaded and RBOB counted
  once).
- Brent, gasoil, cotton, coffee, cocoa and sugar, making 25 in all.

P3−P1 spreads in % a month (t), 1979–2019:

| | 19 CME-group markets | 25 markets |
|---|---|---|
| relative basis, next month | 0.24 (1.1) | 0.30 (1.5) |
| relative basis, next quarter | 1.53 (3.0) | 2.01 (4.5) |
| relative basis, months 2 and 3 | 0.59 (2.9), 0.67 (3.1) | 0.77 (4.2), 0.91 (4.6) |
| traditional basis, next month | 0.66 (3.1) | 0.73 (3.4) |
| residual basis, next month | 0.68 (3.0) | 0.65 (2.8) |
| relative basis, Fama–MacBeth with controls | 0.010 (1.4) | 0.003 (0.4) |
| relative-basis alpha, % a month | 0.13 (0.6) | 0.13 (0.6) |

**The larger samples don't change the conclusion.** The next-month spread
of relative basis stays at a third of the paper's 81 bp and
insignificant. Traditional and residual basis still forecast the next
month.

Relative basis forecasts months 2 and 3, and the livestock contracts make
this stronger: calendar months explain 69% of the relative-basis variance
for lean hogs and 41% for live cattle. With `--deseason`, the 19-market
next-month spread is 0.12 (t 0.6) and month 3 is borderline (0.56, t 2.0).

After the paper's sample, 2020–2025, the 19-market next-month spread is
−0.08 (t −0.1).

## Caveats

- **Thin cross-section.** The main run has 6 to 13 markets against the
  paper's 24, so a tercile holds 2 to 4 commodities. The 19- and 25-market
  runs above narrow the gap. Standard errors are wide, and an 81 bp
  effect would show as t ≈ 2.8 here. Our point estimate is a third of
  that.
- **Different markets.** The main run is mostly grains and energy, the
  commodities with the most seasonal curves. The larger runs add
  livestock, softs and the other metals.
- **Contract choice.** The paper's data are CSI month-end prices; ours
  roll before delivery. For the monthly energy contracts the paper also
  checks contracts two months apart (their Table A4). We use adjacent
  contracts only.

## References

- Boons, M. and M. Prado (2019). Basis-momentum. *Journal of Finance*
  74, 239–279.
- Gu, M., W. Kang, D. Lou and K. Tang (2024). Relative basis and the
  expected returns of commodity futures. SSRN 3404561.
