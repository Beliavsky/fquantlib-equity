# NAGARCH with daily OHLC ranges for ETFs

[Back to features](FEATURES.md)

**The question.** Does the day's open, high and low improve a daily NAGARCH
of close-to-close returns, beyond what the returns alone carry? Equity ETFs
are the clean case:
- the open, high, low and close all come from one regular session;
- the close is the 4 pm print.

That is the setting the range estimators were designed for. It is not the
setting of commodity futures settlements (see
[COMMODITY_LEVEL_VOL](COMMODITY_LEVEL_VOL.md)), where the settlement does
not line up with the high/low window.

```
fpm run garch_ohlc_fit -- c:\data\spy_ohlc\prices_ohlc.csv --rv spy_rv.csv
```

## Model (`qf_garch_fit`: `nagarch_range_fit`, `nagarch_range_path`, `ohlc_variance`)

NAGARCH-range is ported from garch-bfgs (`garch_fit.f90`,
`fit_nagarch_range`):

    h_t = ω + α (y_{t−1} − θ √h_{t−1})² + γ x_{t−1} + β h_{t−1}

- x is the previous day's range-based variance.
- The recursion starts at h_1 = (ω + γ x̄)/(1 − α(1 + θ²) − β).
- The coordinates are ω = e^{p₁} and θ = p₅, with a softmax over
  α(1 + θ²), γ and β, so their sum stays below 1.
- γ = 0 is NAGARCH.
- Errors are Gaussian, and the fit is BFGS with the analytic gradient, best
  of four starts.

`ohlc_variance` gives one of three intraday estimators:
- Parkinson, ln(H/L)²/(4 ln 2);
- Garman–Klass, 0.5 ln(H/L)² − (2 ln 2 − 1) ln(C/O)²;
- Rogers–Satchell, u(u − c) + d(d − c), with u, d and c the logs of H, L and
  C relative to O.

H and L are widened to cover the open and the close. Optionally the squared
overnight return ln(O/C_prev)² is added.

## Data and design (`app/garch_ohlc_fit.f90`)

**Data.** The input is `prices_ohlc.csv` from the garch-bfgs repository:
daily Yahoo Finance prices of SPY, EFA, EEM, EMB and HYG, from 2007-12-19 to
2026-05-08, 4,624 returns each. The layout has three header rows (symbol,
field, Date) and Open, High, Low, Close and Adj Close for each symbol.
- Open, high and low are scaled by the day's Adj Close / Close. The
  overnight return and the close-to-close return ln(A_t/A_{t−1}) are then on
  the same dividend basis.
- Only EMB has bad bars: 5 days, which fall back to y².

**Models.** NAGARCH, and NAGARCH-range with x equal to:
- Parkinson alone (intraday only);
- the squared overnight return alone;
- overnight² + Parkinson;
- overnight² + Garman–Klass;
- overnight² + Rogers–Satchell.

**Reported statistics.**
- In sample: the log-likelihood, AIC, and a Vuong statistic against NAGARCH
  (Newey–West).
- Out of sample: parameters are fitted before 2019-01-01 and the variances
  run over the whole sample. The program reports QLIKE (log h + y²/h) after
  the split, its difference from NAGARCH and the Newey–West t of that
  difference. A negative difference favors the range model.
- For SPY, with `--rv`: how well each model's h_t, known the day before,
  tracks the realized kernel of [REALIZED_GARCH](REALIZED_GARCH.md).

All five ETFs run in 5 seconds.

## Results

The table is for overnight² + Parkinson, against NAGARCH.

| | ΔLL (in sample) | Vuong | γ | OOS ΔQLIKE (t) | best OOS model |
|---|---|---|---|---|---|
| SPY | +66.6 | 4.75 | 0.17 | −0.021 (−1.6) | overnight² + Parkinson |
| EFA | +56.3 | 3.97 | 0.15 | −0.030 (−3.6) | overnight² + Garman–Klass (−0.031, t −3.8) |
| EEM | +33.9 | 3.18 | 0.12 | −0.014 (−1.7) | Parkinson alone (−0.016, t −3.1) |
| EMB | +62.6 | 2.24 | 0.17 | −0.021 (−1.3) | overnight² + Garman–Klass (−0.025, t −1.4) |
| HYG | +127.6 | 2.63 | 0.20 | −0.030 (−1.9) | overnight² + Parkinson |

**Findings.**
- **Ranges improve NAGARCH for every ETF.** In sample, the gain is 34–128
  log-likelihood points for one extra parameter (Vuong 2.2–4.8). Out of
  sample, QLIKE falls by 0.014–0.031 for all five. The gain is significant
  for EFA (t −3.6) and for EEM with Parkinson alone (t −3.1), and the t is
  −1.3 to −1.9 elsewhere over 7.3 years.
- **The overnight and intraday parts belong together.** The squared
  overnight return alone adds almost nothing (ΔLL 0–23). Parkinson alone
  adds 11–61. Their sum, which estimates the variance of the whole
  close-to-close day, adds the most for every ETF. For EFA, whose underlying
  markets close before the US opens, the overnight return carries 57% of the
  close-to-close variance.
- **The estimator matters little here.** Parkinson, Garman–Klass and
  Rogers–Satchell are within 6 log-likelihood points of each other for
  every ETF. For commodity futures, Parkinson was clearly best. That
  supports the view that the timing mismatch of futures settlements hurts
  the estimators that use the open and the close.
- **Daily ranges nearly match intraday data.** On the 782 SPY days shared
  with the realized kernel, corr(log h_t, log rk_t) is:
  - 0.673 for NAGARCH;
  - 0.699 for NAGARCH with Parkinson;
  - 0.680 with overnight² + Parkinson.

  Realized GARCH, fitted only on those days, reached 0.706 in
  [REALIZED_GARCH](REALIZED_GARCH.md), with 1-minute bars. The daily range
  recovers most of that gain from intraday data, over 18 years instead of 3.
  The realized kernel covers the regular session only, which is why the
  intraday-only range tracks it best.
- **With the range in the recursion, θ loses its usual meaning.** When γ
  takes over the shock, α is small, and NAGARCH keeps the leverage effect
  through a large θ (up to 11; EMB is the exception at 0.6–0.7). The news term α(y − θ√h)² then acts mostly as
  αθ²h, which behaves like β, plus a linear leverage term −2αθ√h·y.
  α(1 + θ²) is no longer the share of the squared shock. Persistence,
  counting γ x̄/ȳ², is 0.98–1.02.

## SPY from 1993

```
fpm run garch_ohlc_fit -- spy_ohlc.csv --split 2008-01-01 --rv spy_rv.csv
```

**Data.** `spy_ohlc.csv`, in the repository root, holds daily SPY Open,
High, Low, Close and Adj Close from Yahoo Finance, 1993-01-29 to 2026-12-24,
in the same layout. It gives 8,534 returns.

**Data quality.** The early bars are noisier because SPY traded thinly then:
- In 1993–1995, the open is at the day's high or low on 22–40% of days, and
  it equals the previous close on 5–14%.
- From 2002 on, both happen on a few days a year.
- No bar has H = L.

**In sample, 1993–2026.**

| model | loglik | Vuong | γ | θ |
|---|---|---|---|---|
| NAGARCH | 27967.7 | | | 1.13 |
| x = Parkinson | 28056.4 | 5.59 | 0.105 | 2.5 |
| x = overnight² | 27974.4 | 2.53 | 0.019 | 1.2 |
| x = ov² + Parkinson | 28092.9 | 6.54 | 0.140 | 7.3 |
| x = ov² + Garman–Klass | 28105.7 | 6.32 | 0.145 | 7.3 |
| x = ov² + Rogers–Satchell | 28099.4 | 5.92 | 0.130 | 4.2 |

**Out of sample.** QLIKE change against NAGARCH, with the Newey–West t in
parentheses:

| model | fit 1993–2007, test 2008–2026 | fit 1993–2018, test 2019–2026 |
|---|---|---|
| x = Parkinson | −0.014 (−1.3) | −0.002 (−0.1) |
| x = overnight² | −0.003 (−2.2) | −0.003 (−1.6) |
| x = ov² + Parkinson | −0.035 (−6.0) | −0.023 (−2.2) |
| x = ov² + Garman–Klass | **−0.038 (−5.9)** | **−0.026 (−2.2)** |
| x = ov² + Rogers–Satchell | −0.035 (−5.0) | −0.025 (−1.9) |

**Findings.**
- **The longer history makes the gain significant.**
  - In sample, the whole-day range (overnight² + intraday) adds 125–138
    log-likelihood points for one parameter, with Vuong 5.9–6.5.
  - Fitted on 1993–2007 only, through the noisy early bars, it lowers QLIKE
    over 2008–2026 by 0.035–0.038, with t −5 to −6.
  - Over 2019–2026, the t is −2.2, up from −1.6 with parameters fitted from
    2007.
- **The intraday range alone does not forecast close-to-close variance out
  of sample** (t −0.1 to −1.3), although it fits well in sample. The
  overnight term is needed.
- **Garman–Klass is now slightly best,** by 13 log-likelihood points over
  Parkinson.
- **The realized kernel result holds.** Full-sample corr(log h, log rk) is
  0.695 for Parkinson against 0.663 for NAGARCH, on 798 days.

## Tests (`test/test_garch_range.f90`)

- The three estimators, with and without the overnight term, match hand
  values (error 2e-20). A widened bar and a degenerate bar are handled.
- With γ = 0, the path gives the `nagarch_nll` likelihood (difference
  2e-14).
- From 20,000 simulated days with an informative x, the fit recovers α, γ,
  β and θ (0.031, 0.127, 0.790, 0.77 against 0.030, 0.120, 0.800, 0.80). Its
  log-likelihood is at least that of the true parameters.

## Next steps

- Student-t errors.
- The same γ x term in the unit-mean NAGARCH of the commodity panel
  (`qf_level_vol`).

## References

- R. F. Engle and V. K. Ng (1993), Measuring and testing the impact of news
  on volatility.
- M. Parkinson (1980), The extreme value method for estimating the variance
  of the rate of return.
- M. B. Garman and M. J. Klass (1980), On the estimation of security price
  volatilities from historical data.
- L. C. G. Rogers and S. E. Satchell (1991), Estimating variance from high,
  low and closing prices.
- N. Shephard and K. Sheppard (2010), Realising the future: forecasting with
  high-frequency-based volatility (HEAVY) models.

See [BIBLIOGRAPHY](BIBLIOGRAPHY.md).
