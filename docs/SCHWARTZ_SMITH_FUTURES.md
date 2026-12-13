# Schwartz–Smith commodity futures curve

A **qf-equity extension**, based on [Schwartz and Smith (2000)][paper], not a
QuantLib port. The library takes today's observed futures prices as inputs;
it models how contracts across that curve move together. It does not infer
today's curve or a risk premium from historical spot prices.

For a contract delivering at time `D`, the instantaneous log-return loadings
at time `s <= D` are

```text
short shock: short_volatility * exp(-mean_reversion * (D-s))
long shock:  long_volatility
```

The two Brownian shocks have constant factor correlation. Under deterministic
rates the future is modeled as a martingale; its log drift is minus half its
instantaneous log variance. Integration up to option expiry yields terminal
log covariance for **any pair of deliveries**, including different pairs at
a common expiry. In particular, the factor correlation is not the terminal
correlation of the two futures. Integrals are analytic and use stable
small-mean-reversion limits. For a zero-strike spread the common long shock
cancels in the log ratio, so the exchange-option width is computed without
subtracting two nearly identical variances.

## API

`qf_schwartz_smith` exports:

- `schwartz_smith_model(mean_reversion, short_volatility, long_volatility,
  factor_correlation)`. All parameters are shared by the curve. Mean reversion
  is nonnegative (inverse years), and the vols are annualized log-return vols.
- Pure elemental `schwartz_smith_pair(model, option_time, first_delivery,
  second_delivery)`, with all times in years from valuation. Returns each
  total log standard deviation, log covariance, terminal log correlation,
  the standard deviation of the log price ratio, and status. If a leg is
  deterministic the returned zero correlation is a convention, not a
  correlation estimate.
- Pure elemental `schwartz_smith_futures_option(model, market, side, strike)`
  uses the exact Black–76 marginal distribution. It returns the existing
  `black76_result`; its vega is with respect to the effective annualized Black
  vol, **not** either model factor volatility.
- Pure `schwartz_smith_spread_strip(model, market, side, strike, out)` shares
  the market/model inputs across strikes. The zero-strike exchange option is
  exact in the model; nonzero strikes use the existing **Kirk approximation**,
  with its numerical domain and accuracy limits.

Pricing uses Actual/365 Fixed between valuation and option expiry.
The two futures maturities are separate inputs. Premium style and the
idealized daily-margin convention agree with the standalone futures pricers.
Use positive futures for this lognormal model. Smile/skew, seasonality,
negative futures prices, factor calibration, and early exercise are outside
this release.

## Run

```sh
fpm run --profile release schwartz_smith < fixtures/schwartz_smith.txt
```

The first line is the number of cases. A header per case gives valuation,
option expiry, first delivery and second delivery (ISO dates), the two futures
prices, option expiry discount, margining code, the four model parameters
(in the order above), and the number of rows. Each row is `side K1 K2 Kspread`;
side is +1 for calls, -1 for puts. Output includes the model covariance and
correlation and the prices of both outright options and the spread option.

## Example and verification

At a fixed 90-day exercise horizon, hold the futures prices (78 and 75),
discount (0.99), strike (3), first delivery (day 120), and model parameters
(1.7, 0.38, 0.15, 0.25) fixed:

| Second delivery | Second annualized Black vol | Terminal log correlation | Spread call (Kirk) | Conditional quadrature |
|---|---:|---:|---:|---:|
| Day 151 | 30.89% | 0.99873 | 0.72460 | 0.72405 |
| Day 455 | 17.33% | 0.84964 | 3.34045 | 3.34036 |

The first future's annualized Black vol is 34.16% in both cases. This is a
sensitivity example, not a market estimate: a more distant second contract
can have lower outright volatility but hedge much less of the first contract's
risk.

The reproducible checker covers 1,092 rows, four parameter sets, and
multiple delivery/expiry pairs. It integrates the instantaneous covariance
numerically, checks that covariance increments are positive semidefinite
to roundoff, and independently prices the outrights and zero-strike spreads.
Nonzero-strike Kirk results match the actual QuantLib engine given the same
integrated inputs. Their worst error versus conditional quadrature on this
panel was 0.02651 per unit.

```sh
python tools/check_schwartz_smith.py /path/to/schwartz_smith --json benchmarks/schwartz_smith.json
```

This optional checker uses SciPy and QuantLib 1.44. The Fortran build does not.

[paper]: https://pubsonline.informs.org/doi/10.1287/mnsc.46.7.893.12034
