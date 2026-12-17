# Joint SPX/VIX calibration by a martingale Schrödinger problem

`qf_vix_schrodinger` implements Guyon's nonparametric joint calibration
(Guyon, "The joint S&P 500/VIX smile calibration puzzle solved", Risk 2020).
It finds the joint law of

    X1 = S_T1/F_T1,   V = VIX_T1 (points),   X2 = S_T2/F_T2,   T2 = T1 + 30/365,

closest in relative entropy to a reference law μ, subject to:

- **Martingale:** E[X2/X1 − 1 | X1, V] = 0.
- **VIX consistency:** E[(2/τ) l(X2/X1) | X1, V] = (V/100)², with
  l(y) = −ln y + y − 1 and τ = 30/365. This is the log-contract
  definition of VIX², conditional on time-T1 information.
- **Market quotes:** SPX options at T1 and T2, VIX options at T1, and the
  VIX future.

Whenever the three markets are consistent, the fitted law prices them
exactly. A failed fit therefore shows that no continuous model
(within the grid) is consistent with the three markets.

## Method

- **The dual.** The solution is a Gibbs law,
  μ·exp(θ·φ + Δ(X1,V)(X2/X1 − 1) + Γ(X1,V)((2/τ)l − (V/100)²)), where φ
  are the quoted payoffs. The dual function is

      D(θ) = θ·p − ln Z(θ) − ½ Σ (s_j θ_j)²,

  where p are the quotes and s_j are optional pricing tolerances.
- **Inner solves.** For each (X1, V) node, a 2-D damped Newton solve
  gives the potentials (Δ, Γ). It stops on the Newton decrement and is
  warm-started from the previous outer iterate.
- **Outer solve.** Newton on θ, with the exact Hessian:

      Cov_μ(φ) − Σ_n π_n Cov_n(φ_T2, c) Cov_n(c)⁻¹ Cov_n(c, φ_T2) + diag(s²).

  The middle term accounts for the potentials re-solving as θ moves.
  Linear systems use Cholesky with a growing ridge, and steps use an
  Armijo line search.
- **Tolerances.** With s_j > 0 the model price is quote − s_j²θ_j. The fit
  then trades pricing error against entropy rather than failing.
- **Reference law.** (ln X1, ln V) is bivariate normal with ATM
  standard deviations and correlation ρ (default −0.7). Given the node,
  X2/X1 is lognormal with standard deviation (V/100)√τ, floored at 1.5
  grid steps.
- **Grids.** The grids are log-uniform, and the X1 grid is a subset of the
  X2 grid. Each grid has at least 3 steps per average log gap between its
  quoted strikes. With fewer, the fit can find the quotes infeasible
  (this happened at T = 0.13 before the rule). The VIX grid spans ±4
  reference standard deviations, widened to cover the quoted VIX strikes.

The fitted law answers any (X1, V, X2) question:

- `schrodinger_expectation` takes a payoff.
- `schrodinger_forward_call` prices a forward-start call on X2/X1.
- `schrodinger_vix_call` prices a VIX call.
- `schrodinger_vix_given_x1` gives E[VIX | X1].

## CLI

```
fpm run --profile release vix_schrodinger < fixtures/vix_consistency_heston.txt
```

The CLI reads the [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md) fixture format,
which can be followed by these optional lines:

| line | meaning | default |
|---|---|---|
| `grid n1 nv n2` | grid sizes (minimums; quotes can raise them) | 81 61 241 |
| `strikes spx_max vix_max` | most quotes used per slice | 30 20 |
| `tolerance spx_vol vix_vol` | pricing tolerance in vol units (times vega) | 0 0 |
| `solver tolerance max_iterations` | outer stopping rule | 1e-8 60 |
| `reference rho ...` | one fit per reference correlation | −0.7 |

**Quotes used.** Only OTM quotes are used, and only those with vega at
least 1% of the largest and a price of at least 1e-6. VIX strikes are kept
in [0.5F, 3F]. The remaining quotes are subsampled to the per-slice
maximum.

**Output.** Each fit prints:

- `fit`: status, iteration count, seconds, maximum implied-volatility
  errors per market, and entropy.
- `option`: quote and model implied vols. These lines are printed for the
  first reference only.
- `exotic`: forward-start implied vols at 90–110%, E[VIX | X1] at 0.95, 1
  and 1.05, corr(ln X1, VIX), and the joint digital
  P(X1 ≤ 0.95, VIX ≥ 1.25F).

## Results

Both fixtures are described in [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md):

- SPX options and VIX futures from the Heston model.
- VIX options from either Heston or the skewed smile
  0.9 + 0.8 ln(K/F).

Each was fitted for four reference correlations. All 16 fits converged
(status 0).

### Heston fixture: an exact fit and its model risk

Quotes used: at T1 = 0.05, 16 SPX T1, 29 SPX T2 and 17 VIX. At
T1 = 0.13, 28, 25 and 15. Every fit matches all quotes to within 4e-7
in implied vol, in 10–14 Newton iterations and 17–84 s.

All four laws below price every quote. They disagree on the exotics:

| T1 | ρ_ref | fwd IV 90% | fwd IV 100% | fwd IV 110% | E[VIX \| X1=0.95] | E[VIX \| X1=1.05] | corr(ln X1, VIX) | P(down 5%, VIX up 25%) |
|---|---|---|---|---|---|---|---|---|
| 0.05 | −0.9 | 25.8 | 20.8 | 20.6 | 27.3 | 14.6 | −0.89 | 13.3% |
| 0.05 | −0.7 | 26.4 | 20.6 | 19.6 | 26.1 | 15.9 | −0.72 | 10.3% |
| 0.05 | −0.3 | 27.2 | 20.1 | 18.3 | 24.0 | 18.2 | −0.40 | 6.6% |
| 0.05 | +0.3 | 28.8 | 18.9 | 16.0 | 20.3 | 22.0 | +0.18 | 2.3% |
| 0.13 | −0.9 | 25.3 | 19.6 | 23.2 | 26.1 | 13.7 | −0.89 | 20.0% |
| 0.13 | −0.7 | 26.2 | 19.4 | 21.5 | 24.9 | 14.9 | −0.71 | 16.6% |
| 0.13 | −0.3 | 26.9 | 18.7 | 19.8 | 23.1 | 16.8 | −0.44 | 12.5% |
| 0.13 | +0.3 | 28.1 | 17.0 | 16.9 | 20.6 | 19.8 | +0.07 | 6.5% |

- **Vanillas leave the joint law loose.** SPX and VIX vanillas fix the
  marginals of X1, V and X2/X1, but they barely pin down how X1 and V move
  together. The fitted correlation stays close to the reference value,
  and the joint digital moves by a factor of 3–6 across references.
- **Forward-start smiles are partly pinned.** Forward-start ATM vol moves
  by about 2 vol points and the 90% wing by about 3. The fit to the
  T1 and T2 SPX smiles limits how far they can move.
- **The data-generating reference is the natural choice.** The quotes come
  from Heston with ρ = −0.7. With the reference ρ = −0.7, the
  forward-start ATM vol is 20.6%, against 20.3% from Monte Carlo under
  Heston (test below).

In practice, the spread across references is a measure of model risk for
the exotics. A desk would set the reference from a parametric model, such
as a fitted rough or path-dependent volatility model, and let the
Schrödinger step remove its pricing errors.

### Skewed fixture: a 1 vol point tolerance

The skewed fixture has a VIX smile that is inconsistent with the SPX strip
(see [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md)). It was fitted with
`tolerance 0.01 0.01`.

| T1 | ρ_ref | iterations | seconds | max SPX T1 / T2 IV error | max VIX IV error | corr(ln X1, VIX) |
|---|---|---|---|---|---|---|
| 0.05 | −0.9 | 14 | 267 | 0.17 / 0.28 | 0.09 | −0.87 |
| 0.05 | −0.7 | 14 | 201 | 0.17 / 0.28 | 0.09 | −0.72 |
| 0.05 | −0.3 | 15 | 258 | 0.17 / 0.28 | 0.09 | −0.41 |
| 0.05 | +0.3 | 14 | 289 | 0.17 / 0.28 | 0.09 | +0.16 |
| 0.13 | −0.9 | 26 | 113 | 0.01 / 0.04 | 4.38 | −0.80 |
| 0.13 | −0.7 | 24 | 67 | 0.01 / 0.03 | 4.38 | −0.68 |
| 0.13 | −0.3 | 25 | 60 | 0.01 / 0.03 | 4.38 | −0.42 |
| 0.13 | +0.3 | 26 | 215 | 0.01 / 0.03 | 4.38 | −0.04 |

Errors are in vol points. The VIX future is matched to 2e-9 in all fits.

- **T1 = 0.05.** Every quote is matched to within 0.3 vol points. The
  +20 points² variance gap in [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md)
  comes from the whole SPX strip, including far wings. This fit uses only
  the vega-filtered quotes, whose wings are much less binding.
- **T1 = 0.13.** The SPX and core VIX quotes fit within 0.04 vol points.
  Only the VIX wing gives way:
  - For strikes 39–48 (about 2–2.4 F), the model vol is above the quote,
    by up to 1.7 points.
  - At 54–57 it is below the quote, by up to 4.4 points.

  The bend in the quoted smile beyond 2.5F cannot be matched together
  with the SPX strip.
- **Exotics.** Under the tolerance, the exotic spread across references is
  similar to the Heston case. At T1 = 0.05, forward ATM vol is
  18.6–20.4%. The joint digital is 0.8–9.5%.

## Tests

`fpm test test_vix_schrodinger --profile release` takes about 12 minutes.

| check | result |
|---|---|
| Heston quotes at every other strike: exact fit | status 0, 7 iterations, 7 s; errors ≤ 2.5e-11; entropy = dual; node violations 6e-20 |
| Forward-start ATM call against Heston Monte Carlo | 0.02363 vs 0.02323 (implied vol 20.66% vs 20.31%), within 5% |
| Refit at all strikes priced by the fitted law | the law is recovered to 2e-14 |
| Coarse grid (55 × 31 × 121) | 1.1 s; forward ATM call within 0.25% of the fine grid |
| Dense skewed quotes, exact, 6-iteration cap | not ok (status 6), as required |
| Dense skewed quotes, 1 vol point tolerance | status 0, 19 iterations; model = quote − s²θ to 1e-9; every VIX vol matched to 4 digits, while the SPX quotes give way (price errors up to 4e-4) |

The two dense cases run on a 156 × 56 × 334 grid and take about 5–7
minutes each.

## Limitations

- **One SPX expiry pair.** The model covers one pair (T1, T1 + 30 days)
  and the VIX at T1. A full term structure needs a chain of such
  problems, or the dynamic version of the problem.
- **Discrete law.** The law lives on a grid, so path-dependent exotics
  beyond T2 are out of scope.
- **Reference choice.** The reference law is a modeling choice, and as
  the Heston table shows it drives the exotic prices.
