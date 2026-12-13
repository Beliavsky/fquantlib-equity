# Choi quadrature for European basket strips

Targeted long-only port of [QuantLib 1.44 ChoiBasketEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/basket/choibasketengine.cpp)
and its [single-factor conditional pricer](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/basket/singlefactorbsmbasketengine.cpp).
See also [Choi's paper](https://arxiv.org/abs/1805.03172). Inputs are the
same fixed-holdings, single-expiry lognormal constituents as in
[the simulation pricer](EUROPEAN_BASKET.md). This version does not price
signed holdings, path-dependent contracts, or rebalanced portfolios.

```sh
fpm run --profile release choi_basket < fixtures/choi_basket.txt
```

The pure strip API in `qf_choi_basket` accepts 1–5 names, positive
strikes, annual lognormal volatility, and log-shock correlations.
Use the effort parameter, tensor-node budget (up to 200,000, plus a
10-million leg-node work guard) and optional QuantLib-style control.
Effort 6 or 10 is a starting point, not a numerical error bound.
One tensor Gauss–Hermite grid is shared across the strip. At each node
a scalar solve locates the exercise threshold and truncated normal
moments give the conditional price. As in QuantLib, loadings that would
make the conditional payoff nonmonotone are repaired and the direction
is renormalized. The remaining factor columns are found by a symmetric
eigenproblem on residual covariance, equivalent to retaining the
nonzero singular modes of the transformed factor.

The control adjusts premiums using the quadrature's forward error.
Raw and adjusted premiums, quadrature forward, sign repair, node count,
orders (via the library), and effort reduction are visible. A negative
corrected estimate is flagged rather than clipped. An indefinite
correlation matrix is rejected (status 1). If the tensor budget or
64-node-per-axis limit binds, effort is reduced and flagged, not
certified converged.

Exact cases include all-deterministic, perfectly comoving active
constituents (even with different positive volatilities), and the
equal-weighted-forward, equal-volatility two-name basket at correlation
−1. The latter is a scaled cosh of a normal draw and is not deterministic.
Unsupported singular cases give status 67 without perturbing the input.
Use the simulation engine in those cases.

CLI: first the number of cases, then each case header
`nassets nlegs maturity discount effort budget control`, followed by
one row per asset `forward volatility holding`, one per correlation
matrix row, and one per option `side strike`. Side is 1 for a call or
−1 for a put. Control is 1 for enabled or 0 for off.

## Verification and timing

`python tools/check_choi_basket.py CHOI_EXE SIMULATION_EXE OUTPUT.json`
uses optional QuantLib 1.44, NumPy, and SciPy. Maximum difference over
260 QuantLib prices was 4.6e−10. The exact −1 example at forwards 100,
50/50 holdings, 30% volatility, one year and discount 0.97 gives an
ATM call and put of **2.08111813**. Near-singular inputs can still strain
the capped quadrature, as documented by the independent stress panel.

At a fixed 0.003 maximum absolute error criterion on synthetic 10-leg
strips, Choi needed 3–4, 6–16, and 144 nodes (2, 3, and 5 assets),
while the smallest passing Sobol run tested used 65,536 terminal
draws. On the measured machine Choi was faster on all three strips.
The timings include executable and I/O overhead and do not generalize
to strained correlations, higher dimension, or other panels.

The nearly anti-correlated test at correlation −0.9999 missed the
independent price by as much as 0.01295 with a reduced order of 63.
The exact symmetric −1 limit is a separate case, not evidence of
accuracy just inside the boundary.
