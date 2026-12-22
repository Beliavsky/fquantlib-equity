# Realized GARCH for SPY

[Back to features](FEATURES.md)

Does a realized measure of variance, built from intraday data, improve a daily
GARCH model of SPY? This guide covers the first step towards the VIX-option
pricing of Tong and Huang (2020). It fits the model under the historical
measure, against NAGARCH benchmarks.

```
python tools\spy_realized.py c:\python\databento\data_1min\spy_1min_databento.csv spy_rv.csv
fpm run --profile release realized_garch_fit -- spy_vxx_vix.csv spy_rv.csv
```

## Realized measures (`tools/spy_realized.py`)

The input is Databento 1-minute SPY bars, with UTC timestamps that include
extended hours. Only the regular session is used: 09:30–16:00 New York time,
or 09:30–13:00 on half-days.

- **Price path.** The 09:30 open, then each minute's close, carried forward
  over a full 1-minute grid.
- **Measures.** For each day the script writes:
  - `rv1`, the 1-minute realized variance (RV);
  - `rv5`, the 5-minute RV averaged over the five grid offsets;
  - `rk`, a Parzen realized kernel on 1-minute returns;
  - `oc`, the open-to-close return.
- **Kernel bandwidth.** It follows Barndorff-Nielsen, Hansen, Lunde and
  Shephard (2009). Noise is estimated as rv1/2n, and integrated variance from
  the 20-minute subsampled RV.
- **The overnight move is excluded.** The measurement equation's intercept
  absorbs that difference in scale.

`spy_rv.csv` covers 798 sessions, 2023-03-28 to 2026-06-02.
- All eight half-days have their full 210 bars.
- No day has a gap of more than 5 minutes.
- The three measures agree: annualized vol is 11.5% for each, and log rv5 and
  log rk correlate at 0.995.
- Close-to-close vol over the same days is 15.0%.

## Model (`qf_realized_garch`)

This is the log-linear Realized GARCH of Hansen, Huang and Shek (2012), in
the form used by Huang, Wang and Hansen (2017) and by Tong and Huang:

    R_t       = λ√h_t − h_t/2 + √h_t z_t
    log h_t+1 = ω + β log h_t + τ1 z_t + τ2 (z_t² − 1) + γ σ u_t
    log x_t   = ξ + φ log h_t + δ1 z_t + δ2 (z_t² − 1) + σ u_t

- z and u are independent standard normal shocks.
- u_t is the part of the realized measure x_t not explained by h_t and the
  return shock. γ is how much of it feeds into tomorrow's variance.
- With γ = 0 the model is EGARCH-type and driven by returns alone.
- The persistence of log h is β.
- **Estimation.**
  - The joint log-likelihood is l_R + l_x. l_R, the return part, is
    comparable across all normal-shock GARCH models.
  - The fit is by BFGS.
  - Standard errors are sandwich ones with one cluster per day.
- **Test.** `test_realized_garch` checks the filter against a hand
  recursion. It also recovers all 11 parameters from 5000 simulated days, each
  within 1.9 robust standard errors.

## Results, SPY 2023-03-28 to 2026-06-02 (798 days)

All models have normal shocks. "Vuong" compares l_R day by day with
NAGARCH + VIX; a positive value favours the row's model. The last column is
the correlation of each model's variance for day t, which is known the day
before, with that day's log realized kernel.

| model | l_R | l_x | persistence | Vuong | corr(log h, log rk) |
|---|---|---|---|---|---|
| NAGARCH | 2737.2 | | 0.959 | −1.30 | 0.661 |
| NAGARCH + log(VIX/20) | 2743.3 | | 0.926 | 0 | 0.687 |
| EGARCH-type (γ = 0) | 2726.9 | −692.9 | 0.919 | −2.12 | 0.681 |
| Realized GARCH, x = rk | 2738.4 | −654.8 | 0.875 | −0.59 | **0.706** |
| Realized GARCH, x = rv5 | 2737.0 | −611.1 | 0.879 | −0.73 | **0.706** |
| Realized GARCH, x = VIX²/252 | 2708.0 | 807.1 | 0.942 | −2.64 | 0.628 |

The Realized GARCH fit with the realized kernel (robust standard errors in
parentheses):

| λ | ω | β | τ1 | τ2 | γ | ξ | φ | δ1 | δ2 | σ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.094 (0.036) | −1.22 (0.24) | 0.875 (0.024) | −0.233 (0.033) | 0.039 (0.010) | 0.266 (0.071) | −0.25 (1.33) | 1.05 (0.14) | −0.222 (0.023) | 0.058 (0.014) | 0.550 (0.017) |

- **Within the log-linear family, realized variance helps.**
  - Realized GARCH raises the return log-likelihood of the returns-only
    EGARCH-type model by 11.5 points.
  - γ = 0.27 has a robust t-statistic of 3.8.
  - Its variance tracks the next day's realized kernel best of all the models
    (correlation 0.706).
  - The kernel and 5-minute RV give the same results.
- **It does not beat NAGARCH with VIX.**
  - On the return likelihood, Realized GARCH merely matches plain NAGARCH, and
    NAGARCH + log VIX is 4.9 points better (Vuong −0.59, not significant).
  - Part of the gap is the leverage function: the returns-only EGARCH-type
    model is 10 points worse than NAGARCH.
  - So the information in intraday data mostly duplicates what VIX already
    carries.
- **VIX as the measure fails.**
  - VIX² is so smooth (σ = 0.088) that its measurement equation dominates the
    joint likelihood.
  - The fit then gives up 30 points of return likelihood.
  - This is not a fair test of VIX's information content; NAGARCH + VIX is.
- **Persistence is lower than in the paper.** It is 0.875, against their
  0.997 on 2006–2020. Three calm years, with one shock in April 2025, say
  little about long-run persistence.
- **The sample is short.** It is 3.2 years. The standard errors of ξ and φ
  are large, and the measurement equation's level is poorly pinned down.

## Pricing SPX and VIX options

Tong and Huang price VIX options with the model under the pricing measure.
Under Q, h_t+1 still depends only on h_t and the two shocks, so
`qf_garch_options` (kind `garch_rg`) tabulates VIX(h) exactly by quadrature
over u and then z, with no need for the paper's Edgeworth and Taylor
approximations. The appeal was structural: in NAGARCH or Heston–Nandi VIX
moves only with SPX returns, while u gives the variance its own noise.

On the 2026-12-18 SPX and VIX quotes (details and the table in
[GARCH_OPTIONS.md](GARCH_OPTIONS.md#fits-to-the-2026-12-18-quotes)):
- Fitted to SPX alone, Realized GARCH prices SPX best (1.5 index points
  against 7.5 for NAGARCH) but, like the others, misses VIX futures by about
  2 points.
- Fitted jointly, NAGARCH is best on all three blocks (SPX 9.9 points, futures
  0.20, VIX options 0.10 VIX points). Realized GARCH with eta = 0 gives up the
  leverage effect (τ1 0.01) and SPX (26 points).
- With eta free, eta goes to its lower bound and τ2 to its upper bound from
  both a cold and a warm start: the variance shock does not help on these
  quotes.
