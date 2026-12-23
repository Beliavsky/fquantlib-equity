# Options on commodity futures under the fitted factor models

[Back to features](FEATURES.md)

`qf_commodity_options` prices options on futures under the Gaussian factor
models:
- the N-factor model of [COMMODITY_NFACTOR](COMMODITY_NFACTOR.md), with the
  stochastic seasonal and seasonal volatility;
- the two-commodity model of [COMMODITY_PAIR](COMMODITY_PAIR.md).

`--options D` in `commodity_nf_fit` and `commodity_pair_fit` prints option
reports from the last date in the panel.

## Method

**Dynamics of log futures.** Under Q, d ln F(s, T) is a sum of the factor
shocks with loadings e^{−k_i(T−s)}σ_i√v(s), where v is the seasonal variance
multiplier. With the stochastic seasonal there is an additional term
e^{−κ_s(T−s)}σ_s(cos 2πt_del dW_c + sin 2πt_del dW_s).

**Joint distribution at expiry.** At an option expiry t_e ≤ T, the log
prices of any two contracts are jointly normal, with

    cov = Σ_ij σ_iσ_jρ_ij e^{−k_i(T1−t_e)} e^{−k_j(T2−t_e)} V_{k_i+k_j}(t, t_e)
          + σ_s² cos(2π(t_del1 − t_del2)) e^{−κ_s(T1−t_e)} e^{−κ_s(T2−t_e)} B_{2κ_s}(t_e − t)

V_k is the closed-form seasonal-volatility integral (`cnf_vint`). The
covariance is the same under P and Q, because the risk premia shift only the
means.

**Prices.**
- **Options on one contract:** Black (1976) with total standard deviation
  √var (`black_price`). The model's implied volatility is √(var/(t_e − t))
  (`cno_implied_vol`).
  - It falls with time to maturity (the Samuelson effect).
  - With seasonal volatility it depends on the calendar months the option
    lives through.
- **Spread options** on (w1 F1 − w2 F2 − K)⁺:
  - calendar spreads use `cno_spread`, and pair spreads use `cpo_spread`
    (a crack spread is 0.42 F_HO − F_CL, with HO in cents per gallon);
  - two jointly lognormal futures are priced exactly by one-dimensional
    quadrature (`quadrature_spread_value` of `qf_futures_spread`), with Kirk
    (1995) for comparison;
  - with the stochastic seasonal, the correlation falls both with the gap in
    maturity and with the gap in delivery season, through the
    cos 2π(t_del1 − t_del2) term.

**Inputs.**
- Prices are in futures-price units times the discount factor to the payment
  date (df = 1 for daily-margined options).
- The futures prices are the model's, from the filtered state, unless quoted
  prices are given (`fut`, `fut1`, `fut2`). The reports use quoted prices.

## Option reports from the 2026-01-21 data

| run | options expire | log-likelihood |
|---|---|---|
| NG: N = 2 + monthly + stochastic seasonal + seasonal volatility (K = 2) | 1 day before the futures' last trade | 48,791 |
| corn: the same model | 21 days before the futures' last trade (corn options expire about three weeks before) | 43,647 |
| CL–heating oil: separate 2 + 2, HO seasonal | 1 day before the earlier last trade | 69,823 |

At-the-money implied volatility (%) by contract:

| NG delivery | Mar 26 | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec | Jan 27 | Feb 27 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| expiry (years) | 0.09 | 0.18 | 0.26 | 0.34 | 0.42 | 0.52 | 0.59 | 0.68 | 0.76 | 0.84 | 0.93 | 1.01 |
| implied vol | 55.6 | 49.7 | 44.8 | 42.2 | 40.5 | 38.8 | 36.9 | 34.9 | 33.9 | 34.0 | 34.6 | 34.7 |

| corn delivery | Mar 26 | May | Jul | Sep | Dec | Mar 27 | May | Jul |
|---|---|---|---|---|---|---|---|---|
| expiry (years) | 0.08 | 0.25 | 0.42 | 0.59 | 0.84 | 1.08 | 1.25 | 1.42 |
| implied vol | 22.7 | 24.7 | 27.6 | 28.1 | 25.1 | 22.1 | 21.3 | 21.9 |

Implied volatility (%) of a 3-month option on a contract maturing one month
after expiry, by the month in which the option starts:

|  | Jan | Feb | Mar | Apr | May | Jun | Jul | Aug | Sep | Oct | Nov | Dec |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| NG | 41.3 | 38.9 | 38.7 | 39.5 | 39.4 | 38.0 | 37.3 | 39.3 | 43.2 | 46.6 | 47.3 | 45.0 |
| corn | 23.9 | 27.1 | 30.6 | 33.0 | 33.5 | 32.1 | 29.4 | 26.3 | 23.7 | 22.0 | 21.3 | 21.8 |

**Corn.** Seasonal volatility, not maturity, shapes corn's option
volatility.
- The July and September 2026 contracts, whose options run through the
  summer growing season, have 27.6% and 28.1%.
- The March 2026 contract has 22.7%, although it is closer to expiry.
- A 3-month option started in May costs 33.5% against 21.3% in November.
  This is the pattern of the corn options market's weather premium.

**NG.**
- The Samuelson effect dominates: 55.6% at the front, falling to 34% at a
  year.
- Options spanning the winter are dearer: a 3-month option started in
  October or November is at 47%, against 37% in July.
- Winter delivery months (Nov 2026 to Feb 2027) are slightly above October's
  contract, the reverse of the usual decline with maturity.

**Calendar-spread calls** on F_2 − F_j, at the current spread:
- NG April 2026 against later months: correlation from 0.996 for the
  adjacent month to 0.760 for February 2027; prices from 0.040 to 0.191.
- Corn May 2026 against later contracts: correlation from 0.992 down to
  0.894.
- Kirk is within 0.02% of the exact price everywhere, including negative
  strikes.

**Crack spread** 0.42 F_HO − F_CL (about $32–38 a barrel):

| contract | 1 | 3 | 6 |
|---|---|---|---|
| expiry (years) | 0.08 | 0.42 | 1.0 |
| at-the-money call ($/bbl) | 1.96 | 3.35 | 4.21 |
| correlation of the legs | 0.888 | 0.909 | 0.927 |

Kirk underprices by up to 0.01.

These are model prices. Calibrating to quoted options, or comparing with
them, needs option quotes, which these data do not have.

## Verification (`test/test_commodity_options.f90`)

| check | result |
|---|---|
| one random-walk factor: implied volatility = σ at every expiry and maturity | 0 |
| option expiring after the futures | NaN |
| covariance symmetric and equal to the variance for one contract | 0 |
| December/June correlation, with and without the stochastic seasonal | 0.766 against 0.907 |
| N = 2 + harmonic seasonal + stochastic seasonal + seasonal volatility, Euler Monte Carlo under Q (100,000 paths, 300 steps): call 5% out of the money | z −0.01 |
| the same, put | z 2.20 |
| the same, December − June calendar-spread call | z 0.07 |
| common-trend pair: spread call 0.42 F_B − F_A by Monte Carlo under Q | z −0.26 |

The put shares its paths with the call, so by put–call parity its larger z
is the Monte Carlo error in the mean of F: 0.1% of F, or 1.3 standard
errors.
