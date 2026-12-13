# Exercise strips from a fitted eSSVI smile

This is a **qf-equity extension**, not a QuantLib port.
`qf_essvi_exercise:essvi_exercise_strip` returns European, Bermudan
and American finite-difference results across mixed calls and puts
at one selected fitted expiry. All three use the same fitted
volatility and coefficient table. The payoff rollbacks are independent;
no shared-matrix speedup is claimed. Inspect both the strip status and
the per-contract results.

Supply a fitted smile, fitted year fractions and quote ranges, the
selected expiry index, option sides, spot and strikes, flat rates and
continuous dividend yields, and the earlier Bermudan exercise times.
Rates and yields must be consistent with the forwards used to fit the
input: `F(t) = spot*exp((r-q)*t)`. Times are in years and must be sorted;
expiry exercise is included, so do not pass expiry as an extra date.
An empty earlier schedule gives European exercise. Exercise at zero may
be supplied explicitly. The American calculation permits exercise at
all time steps. This is not a trading-calendar adapter.

The linear short-end rule fills in time before the first fitted expiry.
Strike wings are bounded by the required explicit `wing_limit` in
absolute log-forward moneyness; a too-small cap rejects the strip rather
than clipping coefficients. Results include the required log extent
and the count of tagged wing samples. Table checks for calendar
derivative and density are sampled, not a global arbitrage proof.
The time solver inserts all relevant fitted-expiry knots and supplied
exercise dates. Coefficients are looked up at moving-forward
moneyness, but exercise and discounting happen in **currency units**.
Using a normalized expiry strike as a fixed early-exercise strike
would generally price a different contract.

## Try and verify

```sh
fpm run --profile release essvi_exercise_demo
fpm test --profile release test_essvi_exercise
python tools/check_essvi_exercise_oracles.py
```

The demo fits a reproducible synthetic skewed eSSVI smile, then prices six
contracts with spot 100, two expiries (0.375 and 0.75), rate 7.5% and
continuous yield 9%. At expiry 0.75, the strike-85 call illustrates the
effect of adding exercise dates:

| European | 1 earlier date | 31 nested earlier dates | American |
|---:|---:|---:|---:|
| 16.18186 | 16.62613 | 16.89882 | 16.91403 |

All six European prices agree with the analytic fitted-smile prices
within $0.003 per share. The regression checks ordering across the
two nested calendars and all six strikes/rights, and that permission
to exercise earlier does not lower value. For an independent flat-vol
limit, European prices use Black–Scholes, one-date Bermudans use
Gaussian quadrature over the exact stock distribution at the decision
date, and American prices use QuantLib 1.41. The Python script can
rerun that last oracle with `--quantlib`. Both rights in the flat-vol
test match those oracles within $0.0015 per share.

No cash dividends, implied-vol shocks, curve bootstrapping, or external
market validation of the early-exercise premium are included. The
earlier SPXW replay validates only European repricing.
