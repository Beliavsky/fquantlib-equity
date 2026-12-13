# Correlated European basket strips

This qf-equity extension prices a strip of European calls and puts on a
fixed-holdings, long-only arithmetic basket. Constituents follow correlated
lognormal terminal distributions, with one expiry and currency. Supply each
constituent's forward, its annual lognormal volatility, its nonnegative
holding in units, the correlation matrix of **log shocks**, and the
basket expiry discount. Holdings are not normalized. The basket is the sum
of holdings times terminal prices. Dividends and financing can be
reflected in the supplied forwards, but the engine does not model
rebalancing, actual ETF tracking or expenses, stochastic yields or rates,
smiles, or early exercise.

```sh
fpm run --profile release european_basket < fixtures/european_basket.txt
```

`qf_basket_european::european_basket_strip` is pure. Supports 1–50
constituents, up to 4,096 legs, and positive strikes. Simulation modes
are 1 (scrambled Sobol, power-of-two paths per replicate) and 2 (Philox),
with explicit seed and 2–128 replicates. No path time stepping is needed
under the model. Exact deterministic and common-lognormal-factor cases
use the analytic limit, including fixed holdings plus a lognormal component.
The Cholesky factorization accepts semidefinite inputs within numerical
tolerance, and rejects materially asymmetric, non-unit-diagonal, or
indefinite inputs rather than repairing them.

Every leg uses the same terminal baskets. Sample call/put parity holds
with the sampled basket forward; its difference from the input basket
forward is reported, not silently removed. Reported standard errors
are estimated from replicate means. Rerun matched scenarios with
the same inputs except correlation and the same seed to form *paired*
replicate differences; a different effective rank or factor ordering can
change the strength of coupling. The error estimate covers integration
error for a given model, not parameter or model risk. A simulated leg
with no positive payoffs is flagged status 5 with zero sampled price
and **unavailable** standard error. It is not a certified zero premium.
Invalid individual legs are status 1 and don’t invalidate a good strip.

CLI: after the number of cases, the header for each case is
`nassets nlegs maturity discount mode paths_per_replicate replicates seed`.
Then give one row per asset `forward volatility holding`, followed by
the full matrix row by row, then one row per leg `side strike`.
Use 1 for a call and -1 for a put. The CSV lists the replicate prices in
a semicolon-separated field, and the positive payoff count is across
all generated paths. Analytic rows have no simulated payoffs and a zero
standard error. Prices are discounted per option payoff unit.

## Independent checks

Run `python tools/check_european_basket.py EXECUTABLE OUTPUT.json`
(QuantLib 1.44, NumPy, SciPy; optional and not native build dependencies).
40 two-asset prices matched independent conditional Gaussian integration
within 0.00054 per basket point. Four prices agreed with
[QuantLib's European basket Monte Carlo](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/basket/mceuropeanbasketengine.hpp)
within 0.53 combined standard errors. Ten three-asset cases matched
[QuantLib's Choi engine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/basket/choibasketengine.hpp)
within 0.00038. The benchmark JSON also includes a 50-asset test
and illustrative runtimes, which are machine-dependent.

In the two-asset synthetic example, raising correlation from 0.35 to
0.80 raised the ATM call from 8.98086 to 10.32737. Matched Sobol replicates
gave a standard error of 0.000142 for the change versus 0.000380 when
ignoring the cross-scenario covariance. Neither number measures how
accurately the assumed correlation describes a traded ETF or index.
