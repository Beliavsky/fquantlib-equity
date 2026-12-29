# Basis-momentum

Boons and Prado (2019), "Basis-momentum" (*Journal of Finance* 74,
239–279; SSRN 2587784), define basis-momentum as the 12-month return of
the first-nearby contract minus that of the second-nearby contract, both
rolled:

    BM = prod(1 + R1) − prod(1 + R2)   over months t−11..t

Basis-momentum is roughly the curvature of the front of the curve plus a
change in its slope. On 21 commodities, August 1960 to February 2014,
they find:
- **Sorts.** Ranking on BM, the four highest minus the four lowest
  (High4−Low4) earn 18.4% a year in nearby returns (t 6.7) and 4.1% in
  first-minus-second spreading returns (t 6.4). For comparison, basis
  earns −10.6% (t −3.9) and momentum 15.0% (t 4.6) in nearby returns, and
  neither earns anything in spreading returns.
- **Pooled regressions.** BM predicts nearby returns (coefficient 10.45,
  t 7.5) and spreading returns (2.34, t 6.9). This survives time and
  commodity fixed effects, and it subsumes basis and momentum.
- **Factor models.** The BM factors have alphas of about 13% (nearby) and
  3.5% (spreading) a year against the Szymanowska et al. (2014) and
  Bakshi, Gao and Rossi (2017) three-factor models.

`commodity_basis_momentum` applies their rules to our panels.

## Method

```
commodity_basis_momentum cl_adj5.txt ho_adj5.txt hu_adj5.txt@2005-09-30 xb_adj5.txt c_adj5.txt w_adj5.txt
    ct_adj5.txt fc_adj5.txt lc_adj5.txt lh_adj5.txt gc_adj5.txt si_adj5.txt hg_adj5.txt bo_adj5.txt
    sm_adj5.txt s_adj5.txt kc_adj5.txt cc_adj5.txt --end 2014-02 [--start YYYY-MM] [--skip K]
```

**Data.** The inputs are panels of the first five consecutive contracts,
built from the Bloomberg files (kept outside the repository):

```
python tools\futures_panel.py c:\python\liquids\contracts\unadjusted\CL.csv c:\data\futures_panels\cl_adj5.txt --tenors 1,2,3,4,5 --daily
```

`tools/futures_panel.py` now has the exchanges' last-trading-day rules
for cocoa, coffee, cotton, sugar, ICE gasoil, live and feeder cattle and
lean hogs.

**Commodities.** Our Bloomberg data start in 1972. Of the paper's 21
commodities we have 17:
- energy: crude oil, heating oil, unleaded gasoline and then RBOB;
- grains and oilseeds: corn, wheat, soybeans, meal, soybean oil;
- softs and fibre: cotton, coffee, cocoa;
- livestock: feeder cattle, live cattle, lean hogs;
- metals: gold, silver, copper.

We lack rough rice, oats, lumber and orange juice. Their larger set of 32
adds natural gas, gasoil, sugar, palladium and platinum, which gives us
22.

Definitions, following section I of the paper:
- **Contracts.** At the end of month t, the first nearby is the nearest
  contract whose last trading day falls after month t+2 ("expiration after
  t+2", as in Szymanowska et al. 2014) and that is still in the panel at
  the end of month t+1. The second and third nearby are the next two
  contracts. `--skip 1` relaxes the rule to expiry after month t+1.
- **Returns.** R1 and R2 are the simple returns of the first and second
  nearby in month t+1. The nearby return is R1 and the spreading return
  is R1 − R2.
- **Characteristics.**
  - basis B = F2/F1 − 1 (positive in contango) and B2 = F3/F2 − 1;
  - momentum M = prod(1 + R1) − 1, and M2 likewise for R2;
  - Curv = Σ (B2 − B) over months t−11..t−1;
  - Slope = B2(t−12) − B(t).

The output reproduces the paper's tables:
1. **Table I.** High4, Mid and Low4 portfolios on BM, B and M:
   annualized nearby and spreading returns, t and Sharpe ratios. A month
   needs at least 8 commodities.
2. **Table II.** Pooled regressions of monthly returns (in %):
   - models (1) to (7), with time and/or commodity fixed effects
     (alternating projections) and standard errors clustered by month;
   - model (7) before and after January 1986;
   - the decompositions into M and M2, and into Curv and Slope.
3. **Table III.** Factor statistics, and the alphas of the two BM factors
   against the two benchmark models (Newey–West t with one lag), with the
   GRS test.
4. **Table IA.III.** High4−Low4 returns by decade.

## Results: the paper's sample, to February 2014

### Sorts (Table I), 17 commodities, 1973-01 to 2014-02

High4−Low4 returns, annualized % (t), with the paper's values alongside:

| sorted on | nearby | paper | spreading | paper |
|---|---|---|---|---|
| basis-momentum | **17.43 (5.8)**, Sharpe 0.90 | 18.38 (6.7), 0.92 | **4.24 (5.9)**, Sharpe 0.92 | 4.08 (6.4), 0.88 |
| basis | −11.52 (−3.7) | −10.61 (−3.9) | 0.82 (1.0) | −0.77 (−1.1) |
| momentum | 13.10 (3.5) | 15.02 (4.6) | 0.60 (0.8) | 0.53 (0.8) |

**The sorts replicate almost exactly.** BM's High4, Mid and Low4 nearby
returns are 16.0, 2.4 and −1.4% (paper 15.6, 5.0, −2.8). Its spreading
returns are 1.6, −0.1 and −2.7% (paper 1.25, −0.06, −2.83).

Other runs:
- **22 commodities** (their larger set): BM earns 18.1% nearby (t 5.4)
  and 4.25% spreading (t 5.4). The paper's larger set gives 22.1% and
  5.0%.
- **`--skip 1`**: 16.4% and 4.1%.

### Factors and alphas (Table III)

| | ours, alpha % a year (t) | paper |
|---|---|---|
| BM nearby vs Szymanowska et al. | 14.27 (4.8) | 13.82 (5.6) |
| BM spreading vs Szymanowska et al. | 4.52 (6.3) | 3.49 (6.1) |
| GRS, both factors | F 24.9, p 5e−11 | F 23.1, p 2e−10 |
| BM nearby vs Bakshi, Gao and Rossi | 12.36 (4.2) | 12.76 (5.2) |
| BM spreading vs Bakshi, Gao and Rossi | 3.39 (5.0) | 3.32 (5.4) |
| GRS, both factors | F 14.6, p 7e−7 | F 19.6, p 5e−9 |

The betas match too. BM nearby loads −0.29 on the basis factor (paper
−0.39) and 0.14 on momentum (0.11). The correlation of the two BM
factors is 0.45 (paper 0.50).

### Pooled regressions (Table II)

These are weaker than the paper's over our full sample, mainly because
of 1973–74. Our pre-1986 half is 13 years, against their 26. It begins
with the 1973 soybean squeeze and the 1974 commodity boom, when BM took
extreme values that the next month's returns did not follow.

BM coefficient on monthly nearby returns in %, t in parentheses:

| model | 1973–2014 | 1975–2014 | paper |
|---|---|---|---|
| (1) BM only | 6.52 (2.3) | 8.50 (4.4) | 10.45 (7.5) |
| (4) time and commodity FE | 4.01 (1.8) | 7.72 (4.1) | 9.16 (6.8) |
| (7) with B and M, both FE | 2.68 (1.1) | 6.87 (3.4) | 9.19 (6.2) |
| (7b) from 1986 | 7.16 (3.1) | 7.16 (3.1) | 8.22 (4.1) |

For spreading returns the coefficient is 1.84 (t 3.1) in model (1) and
1.57 (t 3.0) in model (7) over 1973–2014. From 1975 the values are 2.49
(t 4.3) and 1.98 (t 3.4); the paper's are 2.34 (6.9) and 2.33 (6.7).

As in the paper:
- **Curvature drives the effect.** In nearby returns Curv gets 6.21 (t
  4.4; paper 6.08) and Slope 8.31 (t 2.5; paper 8.71).
- **The restriction holds.** From 1975, M and M2 get 7.46 (t 3.9) and
  −6.66 (t −3.2), so their coefficients are equal and opposite.
- **Basis and momentum add nothing** once BM is in the regression.

Two decompositions don't line up with the paper:
- Over 1973–2014, M and M2 aren't significant separately (3.46 and
  −2.71).
- Curvature doesn't predict spreading returns here (−0.22, against 1.64
  in the paper).

### Decades (Table IA.III)

BM High4−Low4 nearby returns, annualized %:

| period | ours | paper |
|---|---|---|
| 1973–1979 | 28.8 | 33.9 (1970–79) |
| 1980s | 9.5 | 14.1 |
| 1990s | 19.3 | 13.7 |
| 2000–2007 | 16.6 | 12.8 |
| 2008–2014-02 | 15.5 | 23.6 |

Spreading returns are positive in every period, at 2.0–8.9%.

## After publication: March 2014 to December 2025

| | 17 commodities | 22 commodities |
|---|---|---|
| BM High4−Low4 nearby | 3.4% (t 0.6) | 7.7% (t 1.3) |
| BM High4−Low4 spreading | 1.3% (t 1.2) | 1.8% (t 1.5) |
| alpha vs Szymanowska et al., nearby / spreading | 3.2 (0.6) / 1.7 (1.8) | 8.0 (1.6) / 2.3 (2.4) |
| pooled, model (1) | 10.7 (t 2.6) | 12.0 (t 3.3) |
| pooled, model (7) | 8.3 (t 2.1) | 10.2 (t 2.5) |

Over the 12 years since the sample ends, the portfolio spreads shrank to
a fifth to a half and are no longer significant. The pooled regression
coefficient is as large as before and still significant. Its coefficient
puts weight on the extreme BM values, while the High4−Low4 sort only
ranks.

## References

- Bakshi, G., X. Gao and A. G. Rossi (2019). Understanding the sources of
  risk underlying the cross section of commodity returns. *Management
  Science* 65, 619–641.
- Boons, M. and M. Prado (2019). Basis-momentum. *Journal of Finance* 74,
  239–279.
- Gibbons, M. R., S. A. Ross and J. Shanken (1989). A test of the
  efficiency of a given portfolio. *Econometrica* 57, 1121–1152.
- Szymanowska, M., F. de Roon, T. Nijman and R. van den Goorbergh (2014).
  An anatomy of commodity futures risk premia. *Journal of Finance* 69,
  453–482.
