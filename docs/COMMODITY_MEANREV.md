# Are commodity prices mean-reverting?

Rolled nearby futures prices of grains often reject a unit root (see
[COMMODITY_COINT](COMMODITY_COINT.md)). That can mean three different
things:

1. **The spot price reverts.** High prices bring more planting and lower
   stocks, so they fall back. This is the supply response of the storage
   model (Deaton and Laroque 1992).
2. **The futures curve prices the reversion.** A scarce commodity trades
   in backwardation, so each contract expects no fall even though the spot
   price does (Bessembinder, Coughenour, Seguin and Smoller 1995).
3. **The returns a futures holder earns are predictable.** This would be a
   trading opportunity.

A rolled nearby series can show (1) without (3): rolling from a high
old-crop contract to a lower new-crop one cuts the spliced price exactly
when it is high. `commodity_meanrev` separates the three.

## Method

```
commodity_meanrev c_daily.txt s_daily.txt w_daily.txt ... --reps 2000
commodity_meanrev ... --start 2000-01-01
```

The inputs are the daily panels in `c:\data\futures_panels` (Bloomberg,
kept outside the repository), sampled weekly. Four series are built from
each panel:
- **spliced**: the log price of the 2nd nearby contract, switching contract
  at each roll;
- **excess**: the cumulative same-contract log returns of a position held
  in the 2nd nearby contract and rolled with it. This is the
  excess-return index a futures holder earns;
- **slope**: (ln F₁ − ln F₆)/(τ₆ − τ₁), the annualized log slope between
  the nearby and 6th nearby contracts, positive in backwardation;
- **d**: ln F₁ minus its trailing 5-year mean.

Three tests are applied:
1. **ADF.** On the spliced price, with a constant and delivery-month
   dummies, plus the implied half-life. On the excess index, with a
   constant and trend, because it drifts with the roll yield. The
   p-values are simulated at the sample size.
2. **Variance ratios.** VR(h) of weekly excess returns and of spliced price
   changes, at 4 weeks to 5 years, with overlapping sums and the
   Lo–MacKinlay bias correction. The p-values (lower tail; VR < 1 means
   mean reversion) come from a wild bootstrap that keeps volatility
   clustering.
3. **The curve.** The slope regressed on d, with Newey–West t statistics. If
   the market expects ln F to revert at speed κ per year, then the slope is
   about κ d plus carry. So the coefficient is the implied κ, and ln 2/κ is
   the half-life the curve prices in.

## Results, 1973–2026 (energy and metals from listing)

| | spliced ADF p | half-life (yr) | spliced VR(5 yr) (p) | excess ADF p | excess VR(1 yr) (p) | excess VR(5 yr) (p) | curve κ/yr (t) | curve half-life (yr) |
|---|---|---|---|---|---|---|---|---|
| corn | 0.15 | 2.8 | 0.46 (0.07) | 0.056 | 0.92 (0.62) | 0.54 (0.17) | 0.23 (6.2) | 3.0 |
| soybeans | 0.16 | 2.7 | 0.38 (0.04) | 0.38 | 0.86 (0.51) | 0.74 (0.46) | 0.25 (6.7) | 2.8 |
| wheat | 0.030 | 1.8 | 0.40 (0.04) | 0.25 | 0.99 (0.63) | 0.78 (0.42) | 0.22 (6.5) | 3.2 |
| soybean meal | 0.074 | 1.7 | 0.21 (0.00) | 0.23 | 0.79 (0.19) | 0.74 (0.42) | 0.36 (9.1) | 2.0 |
| soybean oil | 0.27 | 3.0 | 0.50 (0.16) | 0.38 | 0.81 (0.63) | 0.73 (0.59) | 0.17 (5.5) | 4.1 |
| WTI crude | 0.49 | 5.6 | 0.51 (0.10) | 0.83 | 1.27 (0.87) | 1.05 (0.61) | 0.23 (4.5) | 3.1 |
| Brent | 0.42 | 5.2 | 0.63 (0.25) | 0.62 | 1.36 (0.92) | 0.95 (0.55) | 0.22 (4.8) | 3.1 |
| heating oil | 0.55 | 6.5 | 0.58 (0.17) | 0.56 | 1.36 (0.94) | 1.05 (0.59) | 0.26 (5.0) | 2.7 |
| unleaded (1987–2006) | 0.91 | 9.2 | 0.41 (0.16) | 0.91 | 1.13 (0.72) | 1.04 (0.68) | 0.37 (3.6) | 1.9 |
| RBOB (2006–) | 0.024 | 0.8 | 0.43 (0.18) | 0.60 | 1.16 (0.70) | 0.84 (0.50) | 0.25 (5.6) | 2.8 |
| natural gas | 0.027 | 1.4 | 0.37 (0.04) | 0.67 | 1.42 (0.96) | 1.71 (0.91) | 0.58 (10.6) | 1.2 |
| gold | 0.94 | – | 1.41 (0.86) | 0.99 | 1.20 (0.82) | 1.59 (0.89) | −0.03 (−1.5) | – |
| copper | 0.87 | 18 | 1.16 (0.69) | 0.74 | 1.40 (0.93) | 1.62 (0.88) | 0.10 (6.1) | 7.2 |

Since 2000 the pattern is the same:
- the curve κ are 0.13–0.33 for the grains and 0.18–0.25 for oil, with NG
  at 0.51, copper at 0.11 and gold at zero;
- no excess index rejects a unit root;
- the spliced price rejects only for RBOB and NG.

## Findings

- **The spot price of grains and energy mean-reverts, and the curve
  prices it.**
  - The slope of the curve rises with the price's deviation from its 5-year
    mean in every market except gold. The t statistics are 3.6–10.6 and
    R² is 0.23–0.85.
  - The implied half-life of the expected reversion is 2–3 years for the
    grains and oil (soybean oil 4.1), 1.2 years for natural gas and 7 years
    for copper.
  - Gold's curve expects none: its slope is carry, interest minus lease
    rate. This matches Bessembinder et al.: strong for agricultural
    commodities and crude, weak for metals.
- **The spliced price shows the same reversion.**
  - For the grains, the ADF half-life of the rolled price is close to the
    curve's: corn 2.8 against 3.0 years, soybeans 2.7 against 2.8, meal
    1.7 against 2.0.
  - Variance ratios of spliced price changes fall to 0.2–0.5 at five years
    for the grains, natural gas and the oil products.
  - For crude and heating oil, the spliced reversion is too slow to detect
    (half-life 5–6 years) even though the curve prices a 3-year half-life.
- **The excess returns a holder earns do not revert.**
  - No excess-return index rejects a unit root at 5%. Corn is closest, at
    p 0.056.
  - No variance ratio is significantly below 1. The five-year ratios of the
    grains are 0.54–0.78 (p ≥ 0.17).
  - Nearly all of the mean reversion visible in the rolled price is
    absorbed by the roll: buying after a fall earns the backwardation, not
    the spot's recovery. Each contract is close to a martingale.
- **The earlier soybean and meal rejections were fragile.** In
  `commodity_coint`, the matched crush sample rejected a unit root in
  soybeans (p 0.02) and meal (0.015). Those rejections depend on starting
  in 1972, at the low before the 1973 spike. From February 1973 the
  p-values are 0.09 and 0.07. With weekly data, the ADF test has little
  power at a 2–3-year half-life, which only about 20 cycles of supply
  response span.
- **Energy and copper excess returns trend at 3–12 months.**
  - Their variance ratios are 1.2–1.4 at 13–52 weeks. The upper-tail
    bootstrap p-values are 0.02–0.08 for Brent, heating oil, NG and copper.
  - The ratios stay above 1 at five years for NG (1.7), gold (1.6) and
    copper (1.6).
  - This is the time-series momentum of Moskowitz, Ooi and Pedersen (2012).
    It is in-sample and spread across several horizons, so it is not
    evidence of a profitable rule.
- **Caveats.**
  - A five-year horizon in 50 years gives about 10 independent periods, so
    the long-horizon variance ratios have little power either way.
  - The slope regression measures the expectation under the pricing
    measure. A risk premium that varies with d (a larger backwardation
    premium when stocks are low) would also enter κ.
  - The excess index skips the roll-day mismatch when no contract in the
    panel matches the previous day's contract. The return is then set to
    zero.

## References

- Bessembinder, H., J. F. Coughenour, P. J. Seguin and M. M. Smoller (1995).
  Mean reversion in equilibrium asset prices: evidence from the futures
  term structure. *Journal of Finance* 50, 361–375.
- Deaton, A. and G. Laroque (1992). On the behaviour of commodity prices.
  *Review of Economic Studies* 59, 1–23.
- Lo, A. W. and A. C. MacKinlay (1988). Stock market prices do not follow
  random walks: evidence from a simple specification test. *Review of
  Financial Studies* 1, 41–66.
- Moskowitz, T. J., Y. H. Ooi and L. H. Pedersen (2012). Time series
  momentum. *Journal of Financial Economics* 104, 228–250.
- Schwartz, E. S. (1997). The stochastic behavior of commodity prices:
  implications for valuation and hedging. *Journal of Finance* 52,
  923–973.
