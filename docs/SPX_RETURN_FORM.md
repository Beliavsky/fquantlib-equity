# Simple or log returns for the S&P 500?

[Back to features](FEATURES.md)

Almost every joint SPX/VIX model puts the stochastic volatility on log SPX.
The alternative puts it on SPX itself: the normal, or absolute, volatility
σ_N = σ S is the stochastic factor, and over short horizons simple returns
are nearly normal. `spx_return_form` asks whether the daily data prefer
that.

```
fpm run --profile release spx_return_form -- spy_gspc_vix_indices.csv
```

The input is the repo's Yahoo file of S&P 500 and VIX closes, 9,307 days
from 1990-01-02 to 2026-12-15. It runs in about 20 seconds.

## Method

1. **Moments.** Simple and log returns over 1, 5 and 21 days
   (non-overlapping).
2. **Box–Cox profile likelihood.**
   - **Transform.** x = (R^λ − 1)/λ, where R is the gross daily return:
     λ = 1 is the simple return and λ = 0 the log return.
   - **Fit.** GJR-GARCH on x, with Gaussian and with Student-t innovations.
   - **Jacobian.** The term (λ − 1) Σ ln R makes every λ a density for the
     same R, so likelihoods compare across λ.
   - **Link to CEV.** A CEV price with local volatility σ S^β has
     constant-volatility increments in S^(1−β). Over one day λ therefore
     plays the role of 1 − β: the normal model (β = 0) is λ = 1.
3. **Joint normality with the VIX.** GARCH-standardized returns together
   with the GJR-GARCH-standardized change in ln VIX:
   - Mardia's bivariate skewness and kurtosis (0 and 8 under normality);
   - the correlation in the tails;
   - the spread of yearly correlations.
4. **Leverage.** The change in ln VIX regressed on the index return. If
   the only spot–volatility link were a CEV elasticity, the slope would be
   β − 1: −1 for the normal model, 0 for log-normal with independent
   volatility.

## Results

**Moments.** Simple returns are a little less skewed:

| Horizon | Form | sd | skew | excess kurtosis | JB |
|---|---|---|---|---|---|
| 1 day | simple | 1.13 percent | −0.15 | 10.6 | 43,800 |
| 1 day | log | 1.13 percent | −0.36 | 10.8 | 45,400 |
| 5 days | simple | 2.30 percent | −0.50 | 4.3 | 1,530 |
| 5 days | log | 2.31 percent | −0.71 | 4.8 | 1,980 |
| 21 days | simple | 4.42 percent | −0.56 | 1.8 | 84 |
| 21 days | log | 4.46 percent | −0.80 | 2.4 | 152 |

**Box–Cox.**
- **Both fits prefer simple returns to log returns.**
  - The Gaussian GARCH likelihood is 20.6 points higher at λ = 1.
  - The Student-t GARCH likelihood is 9.9 points higher.
- **Neither likelihood peaks between 0 and 1.** It keeps rising to λ ≈ 6.9
  (Gaussian) or 5.5 (t), and the same holds in 1990–2007 and in 2008–2026,
  with or without 2020:

| Innovations | Best λ | LR against λ = 0 | LR against λ = 1 | t dof |
|---|---|---|---|---|
| Gaussian | 6.9 | 156 | 115 | |
| Student-t | 5.5 | 61 | 41 | 7.0–7.5 |

- **The transform is acting as a skewness correction.**
  - At λ ≈ 6, x compresses the downside far more than a simple return does.
  - The GARCH-standardized residuals are skewed −0.50 for simple returns,
    −0.55 for log returns and −0.21 at the best λ.
  - Excess kurtosis is about 2 in all cases.

  So simple returns win only because they go part of the way toward
  removing the conditional negative skew. Read as a CEV elasticity, λ ≈ 5.5
  means β ≈ −4.5 within a day: volatility rises much faster as the price
  falls than the normal model allows.

**Joint with the VIX.** The return form makes no difference:

| Return | corr with z_v | Mardia skew | Mardia kurt | corr, z < −1 | corr, abs(z) ≤ 1 | corr, z > 1 | sd of yearly corr |
|---|---|---|---|---|---|---|---|
| simple | −0.760 | 1.57 | 17.8 | −0.69 | −0.58 | −0.15 | 0.117 |
| log | −0.761 | 1.55 | 17.8 | −0.69 | −0.58 | −0.15 | 0.117 |

- **Far from bivariate normal.** Mardia kurtosis is 17.8 against 8 for
  either return form.
- **Asymmetric dependence.** The correlation is −0.69 on down days beyond
  one standard deviation and −0.15 on up days. That is not a property of the
  return transform. A model needs it from the volatility dynamics or from
  jumps.

**Leverage.**

| Horizon | Slope of Δ ln VIX on the return | R² | Implied β = 1 + slope | Share a β = 0 model explains |
|---|---|---|---|---|
| 1 day | −4.34 | 0.51 | −3.3 | 23 percent |
| 5 days | −4.22 | 0.53 | −3.2 | 24 percent |
| 21 days | −3.26 | 0.48 | −2.3 | 31 percent |

A 1 percent fall in the index raises the VIX by about 4.3 percent. A normal
model with constant normal volatility raises log volatility by only 1
percent. So it captures about a quarter of the spot–volatility co-movement,
and the rest still needs correlated stochastic volatility.

## Assessment

- **Simple returns fit better than log returns, but the gain is small.**
  - It is about 10–20 log-likelihood points in 9,300 days.
  - It comes entirely from the negative skew.
  - The data want even more compression of the downside than simple returns
    give.
- **The evidence points to a negative elasticity.** Both the one-day
  Box–Cox estimate (λ ≈ 5.5, β ≈ −4.5) and the leverage slope (β ≈ −3.3)
  point to β well below 0, not to the normal model's β = 0. They agree
  because both measure how fast volatility rises as the price falls.
- **The return form does not make the joint distribution normal.** Returns
  and VIX changes are fat-tailed and more correlated in selloffs whichever
  form is used.
- **For option models:** the natural test is a free elasticity β on the
  index, fitted jointly with correlated stochastic volatility to SPX and VIX
  options. With the leverage left to the correlation, β ≥ 0 is the natural
  constraint. That test needs the VIX as a function of both the volatility
  state and the index level, and it is not done yet.
