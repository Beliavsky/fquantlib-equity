# Model-free bounds and joint SPX/VIX arbitrage

`qf_vix_bounds` asks what the SPX smiles alone allow for VIX at T, with no
model, by linear programming on a grid. It answers two questions:

- **What range of VIX future prices is arbitrage-free?** This follows Guyon,
  Menegaux and Nutz (2017).
- **How far must the VIX options and future move to be consistent with the
  SPX smiles?** This is the joint SPX/VIX question of Guyon (2020), measured
  in volatility points.

The convexity gap in [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md) is one necessary
condition. These checks use the whole of both SPX smiles, and the second one
uses the whole VIX smile.

```sh
(cat fixtures/vix_consistency_skewed.txt; echo bounds) | fpm run --profile release vix_consistency
```

## Setting

- Let X1 = S_T/F_T and X2 = S_{T+τ}/F_{T+τ}, with τ = 30 days, be
  forward-normalized SPX prices.
- Their laws μ1 and μ2 come from the SPX calls at T and T + τ, on a common
  grid.
- A model is a law of (X1, V, X2), where V is VIX at T in points, such that:
  - E[X2 | X1, V] = X1 (martingale);
  - V² = 10⁴ (2/τ) E[ℓ(X2/X1) | X1, V], with ℓ(y) = −ln y + y − 1.

ℓ replaces −ln y: the two have the same conditional mean under the
martingale condition, and ℓ ≥ 0.

`call_law(k, c, p, status)` turns normalized, undiscounted calls on a strike
grid into such a discrete law:
- The law's call function interpolates the quotes linearly.
- Mass beyond the grid is placed on the end nodes.
- The mean is restored to exactly 1 by moving a little mass from the modal
  node to an end node.
- Nonconvex quotes give `qf_invalid`.

## Bounds on the VIX future

`vix_future_bounds(x, mu1, mu2, tau, res [, tolerance, max_iterations])`
returns `lower`, `upper`, `upper_attained`, `classical`, `iterations` and
`status`.

- **Lower bound.** Minimizing E[V] is minimizing a concave function. Each
  conditional law of X2 can therefore be taken as a two-point law with mean x1
  (or a point mass at x1), with V determined by it. The result is an exact LP
  over these laws, with the two marginals as its only constraints. The
  martingale condition holds by construction.
- **Upper bound.** By Jensen's inequality, V should depend on X1 alone, so the
  problem is to maximize Σᵢ √(μ1ᵢ Wᵢ) over martingale couplings, where
  Wᵢ = E[ℓ; X1 = xᵢ].
  - Σᵢ Wᵢ = E[ℓ] is the same for every coupling. By Cauchy–Schwarz the
    maximum is the classical bound 100√fv exactly when some coupling makes
    E[ℓ | X1] constant.
  - That condition is checked first with one feasibility LP.
  - Otherwise Frank–Wolfe maximizes the concave objective, using the LP as
    its oracle and warm-starting it.
  - Its duality gap certifies `upper` (≥ the exact maximum on the grid).
    `upper_attained` is the best model found.

## Joint SPX/VIX adjustment

`vix_joint_adjustment(x, mu1, mu2, tau, future, strike, call, weight, res
[, groups, future_weight])` finds the smallest z such that some model's VIX
calls are all within z · weight_m · F of the quotes, with its future within
z · future_weight · F. Calls are undiscounted, in points.

With weight = Black vega / F (undiscounted, per unit volatility), z is the
largest implied-volatility change needed, to first order in the change. For
large changes it overstates them, because it divides price changes by the
quotes' own vegas. future_weight defaults to 1, so
a 1% move in the future costs as much as one volatility point.

The result holds:
- `distance` (z);
- `model_future` and `model_call`, the closest consistent prices;
- the model's VIX law (`v`, `v_law`).

**Formulation.** The variables are masses of (two-point law, VIX node)
pairs. The VIX grid holds:
- every strike, so the model's calls can match any quotes there;
- 6 nodes up to the lowest strike;
- 4 nodes up to max(2F, 1.2 K_max);
- 6 geometric nodes up to the largest VIX any two-point law reaches.

**Groups.** Each (X1 node, VIX node) pair needs its own constraint
E[ℓ | X1, V] = V², and those constraints dominate the LP. `groups` imposes
them on groups of X1 nodes of about equal mass instead (default 4).
- Every model satisfies the grouped constraints, so the grouped distance is a
  lower bound on the exact one, which `groups` equal to the number of X1
  nodes gives.
- A distance clearly above the discretization floor therefore proves a joint
  SPX/VIX arbitrage. A distance near zero proves nothing beyond the grid's
  resolution.

## The LP solver

`qf_sparse_lp` is a revised simplex for maximize c·x subject to Ax = b and
x ≥ 0, with A stored as compressed sparse columns.
- It keeps a dense basis inverse and recomputes it every 300 pivots.
- Phase I starts from artificials, after a singleton-column crash basis.
- Pricing is Devex. The ratio test is Harris's two-pass test with a relative
  pivot tolerance.
- Bland's rule takes over after a run of degenerate pivots.
- Redundant rows are allowed.
- `lp_maximize` can be called again with a new objective from the current
  basis.
- A reported optimum is recomputed from a fresh inverse and must satisfy
  Ax = b to 1e−7 relative. Otherwise the status is `lp_singular`.

It suits the few hundred rows here. It is not a general LP code.

## CLI

In `vix_consistency`, a line

```
bounds [grid [joint_grid [groups [vix_strikes]]]]
```

(defaults 41 21 4 25) adds a `bounds` row and a `joint` row, plus one
`joint_option` row per strike, for each VIX option expiry T that has SPX
slices at T and T + 30 days.

- **SPX grid.** The grid is uniform in moneyness, with 1 a node. It covers
  the range where the later slice's out-of-the-money prices exceed 1e−7.
  Calls are interpolated linearly between quoted strikes.
- **VIX strikes.** Strikes are taken between 0.5F and 3F, subsampled to
  `vix_strikes`. Strikes whose vega is below 1% of the largest are dropped:
  they carry no information and make the LP ill-conditioned.

## Results

Both fixtures share the Heston SPX smiles and VIX futures. They differ in
their VIX options (see [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md)).

| fixture | T | lower | quoted F | upper = classical | joint distance |
|---|---|---|---|---|---|
| Heston | 0.05 | 9.44 | 21.10 | 22.14 | 0.0009 |
| Heston | 0.13 | 6.47 | 19.89 | 21.97 | 0 |
| skewed | 0.05 | 9.44 | 21.10 | 22.14 | **0.176** |
| skewed | 0.13 | 6.47 | 19.89 | 21.97 | **0.0097** |

- **Futures bounds.**
  - The lower bounds are far below the futures, as Guyon, Menegaux and Nutz
    found on market data.
  - The upper bound equals the classical one here: some martingale coupling
    makes E[ℓ | X1] constant.
  - Both futures are inside their bounds. The skewed example's future is
    Heston's, so the futures bounds can't flag it.
- **Joint distance, Heston.** Under 0.002 (0.2 volatility points) on grids of
  15 to 27 SPX nodes. This is the discretization floor.
- **Joint distance, skewed.**
  - At T = 0.05 the distance is 0.176, about 90 times the floor: no
    SPX-consistent model comes within 17.6 linearized volatility points of
    the VIX quotes. That is a joint arbitrage, and it explains why every
    joint fit in [VIX_JOINT.md](VIX_JOINT.md) pays in some block.
  - The closest model's implied volatilities (in `joint_option`) show where:
    - the upside wing, strikes 23 to 62, is about 12 points higher than
      quoted (for example 109% against 97% at K = 23);
    - K = 20 is 8 points higher (94% against 86%);
    - the model puts no mass below VIX 17, so its put there is worth
      nothing and has no implied volatility.

    The quoted VIX calls are too cheap for these SPX smiles. The convexity
    gap says the same thing: the quotes imply too little VIX variance.
  - At T = 0.13 the distance is about 1 point, 5–10 times the floor.
- **Sensitivity.** The skewed distances barely move:
  - SPX grids of 15, 21 and 27 nodes give 0.172–0.179 at T = 0.05 and
    0.0084–0.0102 at T = 0.13;
  - 1, 4 or 21 groups give the same values to four digits.
- **Run time.** The `bounds` line adds 10–15 s per fixture: about 0.2 s per
  expiry for the futures bounds, and 1–7 s for the joint LP.

**Reading the IV columns.** Deep in-the-money strikes have tiny
out-of-the-money values. There the `joint_option` implied volatilities can
differ widely even when the prices agree. The distance itself is weighted by
vega, so it is not affected.

## Verification

`test/test_vix_bounds.f90` checks the following:

- **The LP solver:** a textbook problem, a warm start with a new objective, a
  repeated equality row, and an infeasible system.
- **`call_law`:** mass and mean exactly 1, nonnegative masses, interior calls
  repriced to 1e−6, and nonconvex quotes rejected.
- **A forced coupling** (μ2 on two points). Lower and upper bounds equal the
  closed form to 1e−9, below the classical bound, through the Frank–Wolfe
  path. With a middle node added: lower < attained ≤ upper ≤ classical, with
  a certified gap of at most 1e−4.
- **Constant volatility.** The upper bound is the classical one, within 0.05
  of 100σ, and the lower bound is below half of it.
- **Heston smiles:**
  - the Heston VIX future lies within the bounds;
  - Heston VIX options give a joint distance of at most 0.005, with the model
    prices inside the reported tolerances;
  - the upward-sloping smile gives more than 0.1.

## References

- J. Guyon, R. Menegaux and M. Nutz, Bounds for VIX futures given S&P 500
  smiles, Finance and Stochastics 21 (2017).
- J. Guyon, The joint S&P 500/VIX smile calibration puzzle solved, Risk
  (2020).
