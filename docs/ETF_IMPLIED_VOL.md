# Do VIX and OVX jointly predict the volatility of an energy-stock ETF?

[Back to features](FEATURES.md)

XLE holds US energy stocks. A factor view of its daily variance is

    var(XLE) ≈ β_m² σ_market² + β_oil² σ_oil² + covariance + idiosyncratic,

so VIX², which prices the first term, and OVX², which prices the second,
should both predict XLE's volatility beyond its own history. `etf_iv_vol`
tests this for any ETF and any set of implied volatility indices, in two
model forms.

## Data

- `xle_ohlc.csv` and `spy_ohlc.csv` in the repository root hold daily open,
  high, low, close and adjusted close from Yahoo Finance: XLE from
  1998-12-22 and SPY from 1993-01-29, both to 2026-12-24.
- `asset_class_implied_vols.csv` holds daily closes of VIX, GVZ, OVX and MOVE
  from Yahoo Finance. OVX starts in May 2007, so the sample is 2007-05-11 to
  2026-12-24, 4,938 returns.

## Model

The return is y_t = ln(A_t/A_{t−1}), with A the adjusted close. Open, high
and low are put on the adjusted basis. q_t is the day's range proxy: the
squared overnight return plus Parkinson.

Index k enters as x_k = (IV_k/100)²/252, taken at the close of t − 1. VIX
is computed until 4:15 pm ET, 15 minutes after the ETF's close, so
`--iv-lag 1` takes the index a day earlier to remove that edge.

All models have Student-t errors with variance h_t.

**Log-linear**, as in [RELATED_COMMODITY_VOL](RELATED_COMMODITY_VOL.md):

    log h = c + a log v_f + a_r log v_r + Σ_k b_k log x_k

v_f and v_r are EWMAs of y² and q through t − 1, with estimated decays. The
logs are centered. Fits:
- no index;
- each index alone;
- all indices;
- the indices without the own terms.

**GARCH-X**, i.e. NAGARCH-range with the indices in variance (Engle and
Patton 2001; Han and Kristensen 2014):

    h_t = ω + α (y_{t−1} − θ √h_{t−1})² + β h_{t−1} + γ q_{t−1} + Σ_k d_k x_k

- **Identified form.** It is estimated as
  ω + α y² − 2λ y √h + (P − α) h + γ q + Σ d_k x_k, with λ = αθ and
  P = α(1 + θ²) + β.
  - When the range term takes the shock, α goes to 0 while αθ and αθ² stay
    put: θ = 14–18 with α = 0.002–0.003 on XLE.
  - Only λ (leverage) and P (persistence) are identified along that ridge.
    In the original form the fits stalled there.
- **Signs.** All coefficients are free in sign, but h must stay positive and
  P < 1.
- **Starts.** The first fit starts from the Gaussian NAGARCH-range fit, and
  the others from it with d_k = 0.

**Reported:**
- the joint Wald test of the index loadings;
- with two indices, the loading on the second orthogonalized on the first.
  The residual of log OVX on log VIX is the oil-specific part of implied
  volatility, and its loading equals b_OVX. The total VIX effect is then
  b_VIX + s b_OVX.

```
fpm run --profile release etf_iv_vol -- xle_ohlc.csv --iv asset_class_implied_vols.csv VIX,OVX
fpm run --profile release etf_iv_vol -- xle_ohlc.csv --iv asset_class_implied_vols.csv VIX,OVX --iv-lag 1
fpm run --profile release etf_iv_vol -- spy_ohlc.csv --iv asset_class_implied_vols.csv VIX,OVX --start 2007-05-11
```

A run takes about 10 seconds.

## Results

XLE, 2007-05-11 to 2026-12-24.
- Its annualized volatility is 30.4%, while VIX averages 19.9% and OVX
  39.4%.
- The correlation of log VIX and log OVX is 0.68.

Log-likelihood gains over the model without an index (t of the loading):

| | log-linear | GARCH-X |
|---|---|---|
| + VIX | 28.0 (7.4) | 9.3 (2.1) |
| + OVX | 1.7 (1.9) | 0.6 (0.8) |
| + both | 29.4 (Wald 57.9) | 11.0 (Wald 4.0) |
| OVX residual on VIX, loading (t) | 0.092 (1.75) | |
| indices without own terms | −30.3 | |

Robustness, log-linear (GARCH-X in parentheses):

| | + VIX | + both | OVX residual t |
|---|---|---|---|
| index lagged a day | 20.1 (6.5) | 21.1 (7.8) | 1.42 |
| from 2012 | 20.4 (5.0) | 22.0 (6.8) | 1.81 |
| SPY, same dates | 74.9 (35.3) | 75.5 (35.4) | −1.12 |

**Findings.**
- **VIX predicts XLE's volatility, but OVX adds little beyond it.**
  - VIX adds 28 log-likelihood points to the own close and range EWMAs
    (t 7.4), and 20 when lagged a day.
  - OVX's oil-specific part has a positive loading, but it is significant
    in none of the variants (t 1.4–1.8). OVX alone adds only 1.7 points.
  - So the hypothesis holds for VIX and only weakly for OVX.
- **The OVX loading has the expected sign.**
  - For SPY the oil-specific part of OVX loads slightly negatively
    (t −1.1), and VIX's loading is twice as large (0.96 against 0.45).
  - XLE thus has less market and more oil exposure in its volatility than
    SPY. But the oil part is mostly already in XLE's own range, which
    reacts within a day to oil shocks.
- **Why OVX is weaker than expected.**
  - OVX prices crude oil (the USO ETF's options). The largest XLE holdings
    are integrated majors, whose refining and chemicals businesses offset
    part of their oil exposure.
  - Much of OVX's variation is market-wide fear that VIX already carries.
  - For WTI futures themselves, OVX adds 32–50 points
    ([RELATED_COMMODITY_VOL](RELATED_COMMODITY_VOL.md)). The oil information
    is real but diluted in the equity ETF.
- **The own history still matters more than the indices.** The indices
  without the own terms lose 30 points. As in the commodity studies:
  - the range EWMA carries the own information (a_r 0.65–1.0, t 9–18);
  - the close EWMA's loading is small and negative, with a fast decay
    (λ 0.37–0.41).
- **The log-linear form beats GARCH-X here.**
  - Its index gains are larger (28 against 9), and its best fit has a
    slightly higher likelihood (13,791.4 against 13,790.0).
  - In GARCH-X the indices enter linearly in variance, where VIX² spikes
    (2008, 2020) are too large. In logs they enter as elasticities.
  - In GARCH-X with VIX, persistence P falls from 0.84 to 0.76: the index
    takes over part of the slow component.

**Caveat.** For SPY, the GARCH-X fits with OVX stopped without converging.
Their gains match the VIX-only fit to within 0.04 points.

## How to add more indices

`--iv FILE COL1,COL2,...` takes any number of columns, up to 8. Every model
uses the same dates: those with every index available, each carried forward
over at most 5 missing dates. With more than two indices, every later index
is orthogonalized on the first.

## References

- Engle, R. F. and A. J. Patton (2001), What good is a volatility model?,
  Quantitative Finance 1, 237–245.
- Han, H. and D. Kristensen (2014), Asymptotic theory for the QMLE in GARCH-X
  models with stationary and nonstationary covariates, Journal of Business
  and Economic Statistics 32, 416–429.
