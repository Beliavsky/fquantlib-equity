# Dynamic correlation of SPY and VXX

[Back to features](FEATURES.md)

`spy_vxx_dcc` fits a two-step DCC-GARCH to daily SPY and VXX returns. It asks
how the correlation between the two moves over time, and whether modelling it
gives a better hedge than a rolling regression beta.

```
fpm build --profile release
build\gfortran_*\app\spy_vxx_dcc.exe spy_vxx_vix.csv [start=756] [refit=21]
```

The input file is `spy_vxx_vix.csv`, which has Date, SPY, VXX, VIX, VIX3M and
VVIX columns. Missing index values are carried forward. Returns are daily log
returns on the days VXX trades, starting from its first price change.

## Model

**Step 1: marginals.** Each series gets its own Student t NAGARCH, fitted with
`qf_vx_garch` and robust standard errors. Volatility is scaled by exp(gx'x),
with the covariates x taken at the previous close:

| series | covariates |
|---|---|
| SPY | log(VIX/20) |
| VXX | log(VVIX/100), log(VIX/20), log(VIX/VIX3M), as in [VXX_VOL.md](VXX_VOL.md) |

**Step 2: correlation.** `qf_dcc` models the standardized shocks e_t, which
have unit variance and correlation ρ_t = Q12/√(Q11 Q22):

    Q_t = (1 − a − b) S_t − g N̄ + a e_{t−1}e_{t−1}' + g n_{t−1}n_{t−1}' + b Q_{t−1}

- This is DCC (Engle 2002), with the asymmetric term g of Cappiello, Engle
  and Sheppard (2006).
- n_t keeps a component of e_t only when that component is bad news. Bad news
  means SPY down or VXX up.
- N̄ is the sample mean of n n'.
- The target S_t has unit diagonal. Its off-diagonal is
  tanh(c0 + c1 x1 + c2 x2), with x1 = log(VIX/VIX3M) (curve inversion) and
  x2 = log(VVIX/100).
- With c1 = c2 = 0 the target is the usual constant.
- Shocks are bivariate Student t.
- Standard errors come from a per-day sandwich. They ignore estimation error
  from step 1.

ADCC needs (1 − a − b)S − gN̄ to be positive definite. If it is not, Q can stop
being a correlation matrix. `test_dcc` checks the density, a hand-computed
filter, and recovery of parameters from 4000 simulated days.

## Results, 2018-01-26 to 2026-12-17

There are 2236 days. The raw correlation of returns is −0.762, and of the
standardized shocks −0.771.

**Marginals.**
- SPY: NAGARCH θ = 2.8, ν = 7.5. The VIX loading is gx = 1.00 (SE 0.12), so
  SPY volatility scales one-for-one with VIX on top of the GARCH state.
- VXX: the same estimates as [VXX_VOL.md](VXX_VOL.md) (VVIX 1.73, VIX −0.33,
  inversion 2.77).

**Correlation models.**

| model | log-likelihood | parameters |
|---|---|---|
| constant | −5171.9 | 2 |
| constant + covariates | −5122.8 | 4 |
| DCC | −5069.8 | 4 |
| ADCC | −5069.0 | 5 |
| ADCC + covariates | −5067.9 | 7 |

- **The correlation is dynamic.**
  - DCC beats the constant correlation by LR 204 on 2 degrees of freedom.
  - a = 0.089 (SE 0.011) and b = 0.854 (0.019), so persistence a + b = 0.942
    and the half-life is about 12 trading days.
  - The long-run correlation is tanh(−1.07) = −0.79.
- **No asymmetry.**
  - g = 0.030 (SE 0.026).
  - ADCC against DCC: LR 1.6.
  - Joint bad news (SPY down and VXX up) does not tighten the correlation more
    than other shocks of the same size.
- **Without dynamics, the covariates matter.**
  - In the constant model the covariates add LR 98 on 2 degrees of freedom.
  - An inverted curve gives c1 = −1.30 (SE 0.27), and high VVIX gives
    c2 = −0.72 (0.15). Both make the correlation more negative.
- **With DCC dynamics, the covariates add little.**
  - LR 2.2 on 2 degrees of freedom.
  - c1 = 0.49 (0.64) and c2 = −0.35 (0.34).
  - The covariates mostly proxy for recent shocks, which DCC already uses.

**Correlation by regime.** These are means of the model ρ, with the sample
correlation of the shocks in each regime beside them:

| regime | days | model ρ | sample |
|---|---|---|---|
| all | 2236 | −0.774 | −0.771 |
| VIX curve inverted | 194 | −0.867 | −0.898 |
| VIX curve in contango | 2042 | −0.765 | −0.762 |
| VVIX lowest third | 747 | −0.712 | −0.692 |
| VVIX middle third | 744 | −0.785 | −0.801 |
| VVIX highest third | 745 | −0.826 | −0.834 |
| SPY down 2 sd or more that day | 64 | −0.729 | −0.635 |

- The correlation is most negative when the curve is inverted or VVIX is
  high.
- On the 64 days when SPY itself falls 2 standard deviations or more, the
  shocks are *less* correlated (−0.64). VXX's move on a crash day is not
  proportional to SPY's.
- The model ρ ranges from −0.97 (2026-11-05) to −0.17 (2023-06-16).

**Out-of-sample hedge.**

Setup:
- Every 21 days from 2021-01-28, all models are refit on the expanding window,
  71 times over 1480 days.
- SPY is then hedged with VXX over the following days, using
  β = Cov/Var(VXX) from each model's forecasts.
- Each hedge is compared with a 60-day rolling OLS beta by a Diebold–Mariano
  test, with Newey–West standard errors at 10 lags.

| hedge | vol of hedged SPY | variance reduction | DM vs rolling |
|---|---|---|---|
| unhedged | 0.170 | 0 | −6.21 |
| OLS beta on the window | 0.113 | 0.557 | −2.18 |
| 60-day rolling OLS beta | 0.107 | 0.604 | 0 |
| GARCH vols, constant correlation | 0.104 | 0.623 | 1.53 |
| DCC | 0.104 | 0.625 | 2.08 |
| ADCC | 0.104 | 0.624 | 1.98 |
| ADCC + covariates | 0.104 | 0.625 | 2.12 |

- The GARCH hedges remove about 2 points more variance than the rolling beta.
- Most of the gain comes from the GARCH volatilities, which already use VIX
  and VVIX.
- Dynamic correlation adds only a little: 0.623 → 0.625. It is just enough to
  make the advantage over the rolling beta significant at 5% (DM 2.1).
- The DCC variants are indistinguishable from one another.
