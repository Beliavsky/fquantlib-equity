# Bivariate tree for Merton's jump diffusion (Hilliard and Schwartz)

[Back to features](FEATURES.md)

Hilliard and Schwartz, "Pricing European and American derivatives under
a jump-diffusion process: a bivariate tree approach" (SSRN 398480, 2003),
price options under Merton's (1976) jump diffusion on a lattice with two
axes: one for the diffusion and one for the jumps. The method handles
early exercise and any claim valued by backward induction, such as real
options. `qf_jump_tree` implements it.

## Model and lattice

    dS/S = (b − λk̄) dt + σ dz + k dq,    b = r − d
    ln(1 + k) ~ N(γ', δ²),   γ' = γ − δ²/2,   k̄ = e^γ − 1

ln(S/S₀) = X + Y. X is the diffusion and Y the sum of the log jumps. Each
step of length Δ:

- **Diffusion axis:** X moves by ±σ√Δ, up with probability
  p = ½(1 + √Δ/σ (b − λk̄ − σ²/2)). This is the Nelson–Ramaswamy form of
  the Cox–Ross–Rubinstein tree.
- **Jump axis:** Y moves by jh, j = −m..m, with spacing
  h = √(γ'² + δ²).
- **Jump probabilities:** q_j matches the first 2m moments of Y over Δ.
  The moments come from the cumulants κ_i = λΔ E[J^i] of the compound
  Poisson sum (J the normal log jump).
- **Joint probabilities:** p q_j and (1 − p) q_j, since the two axes are
  independent.

The paper allows the cumulants in place of the moments (μ'_i = κ_i + O(Δ²)).
`jt_cumulants` selects them, but the paper's 5-node prices use the moments,
which are the default. Discounting is e^{−rΔ} by default. The paper's
eq. 10 writes 1/(1 + rΔ) (`jt_simple`), but its prices are reproduced with
e^{−rΔ}.

The jump axis is cut at |ch| ≤ 30 (ln S/S₀ within ±30 from jumps), with
flat values beyond. Without the cut, the paper's real-options example (a
log jump of −0.8 on a 7-node grid with 900 steps) would reach e^{720}.

## Interface

- `jt_price(side, s, k, t, r, d, model, n, m[, american, mode, discounting, h])`
  prices a European or American call or put with n steps and 2m + 1 jump
  nodes. `model = jt_model(sigma, lambda, gamma, delta)`.
- `jt_setup`, `jt_step`, `jt_log_spot` and `jt_width` give the lattice,
  one backward step and the node values. With them you can value any
  claim by backward induction: `test_jump_tree` values Trigeorgis's
  project this way.
- `jt_jump_probabilities` returns the q_j.

## Reproducing the paper (`test_jump_tree`, about 40 s)

| Table | Content | Result |
|---|---|---|
| Eq. 24 | probabilities for mean log jump 0 (cumulants) | exact to 2e-16 |
| 1–2 | Merton benchmarks (8 European calls on futures) | within 0.00006 |
| 1–2 | 5-node tree prices, 25–400 steps (48) | 47 to the last digit; Table 1 panel C at 25 steps prints 2.1730 for 2.1734 |
| 1–2 | 7- and 9-node tree prices (compared to 200 steps) | 61 of 64 differ, by up to 0.017 (below) |
| 3 | American calls on futures, 7-node tree, 100 steps | 9 of 10 to the cent; γ = −0.01, K = 250 prints 6.80 for 6.81 |
| 4 | Amin's puts: Merton, European and American 7-node tree, 200 steps | Merton within 0.0005; European tree within 0.0035; American within 0.0031 of the 7-node column |
| 5 | Trigeorgis's project, GBM and jump diffusion, 900 steps | the nine combinations without salvage within 0.015; salvage not reproduced (below) |

Independent checks: every tree price is set against the Merton series
(`qf_merton`). American prices are also set against the Bates
finite-difference solver (`qf_bates_fd`) with near-constant variance
(vol of vol 0.001):

- Table 3: 200-step tree within 0.006 of the solver.
- Table 4: within 0.0044.

**Conventions.** Tables 1–3 follow Bates (1991): options on futures, so
the cost of carry is 0 (d = r = 0.1). This isn't stated in the paper; we
found it because the printed Merton prices need it. Table 4 is Amin's
example: S = 40, r = 0.08, σ² = δ² = 0.05, γ = 0, λ = 5.

**Seven and nine nodes.** The 5-node column is reproduced exactly, but the
7- and 9-node columns are not.

- When the jump size is fixed (panels A and D), the jump sum over a step
  lives on the lattice. A correct moment match then gives the same price
  with 5, 7 or 9 nodes. The paper's prices differ across node counts: at
  25 steps in Table 1 panel A they print 1.1151, 1.1144 and 1.1133, where
  we get 1.1151 for all three.
- Their printed inverse moment matrices (Appendix A) are correct. Their
  moment formulas are correct apart from a stray term in μ'₈. So the
  difference lies in their code, not in the method.
- Their 9-node prices also converge worse. Table 1 panel B at 400 steps
  prints 1.8791 against Merton's 1.8832. Our 9-node tree gives 1.8819 and
  our 7-node 1.8820, the paper's 7-node value.

**Table 3.** Both the printed tree and the printed finite-difference
column give 6.80 for γ = −0.01, K = 250.
- Our tree gives 6.8053 at 100 steps and 6.8121 at 1,600 steps.
- The Bates solver gives 6.8131 on its finest grid.
- The printed finite-difference column also has 2.18 where the solver
  gives 2.174 (γ = 0.01, K = 265).

**Table 4.** Our American prices agree with the second American column
(within 0.0031) rather than the first (0.0071), so the columns are in the
header's order: Amin, then the 7-node tree. The text has them the other
way round ("the seven-node estimate is $7.030 while the Amin estimate is
$7.021").

**Table 5** (Trigeorgis's project, V₀ = 100, 15 years, r = 0.05). Under
jumps, σ = 0.125, λ = 0.1 and a fixed log jump of −0.8. Under GBM,
σ = 0.2822, the same total volatility.

- **The abandon option is at year 3, not year 2.** It saves the 90 outlay.
  The text says year 2, but the printed values need year 3, the date of
  the "Abandon" density in Figure 9a. The contract option (year 5, saving
  25 for 25 percent of V) and the expand option (year 7, 30 for 50 percent)
  are as described.
- **Each option's value is measured on the same tree:** the project with
  it, less the project without options.
- **Matches:** A, C, E, AC, AE, CE and ACE under GBM, and the same under
  jumps except AC, all within 0.015 (A 22.232 and 17.797 against 22.23 and
  17.81; C 3.146 and 2.801 exactly).
- **A misprint:** AC under jumps is printed as 20.25, but its percent
  column (−18.60) implies 18.23. We get 18.22.
- **Salvage isn't reproduced.** The salvage option ("Max(0, 0.5S), where S
  is the value of invested cash flows attenuated by a 10 percent decay per
  year") is underspecified. We tried ten readings: cumulative or
  per-outlay, with decay by 0.9^t, e^{−0.1t} or linearly, and outlays
  counted before or after payment. None matches both columns. The closest
  give S = 24.40–24.58 against 24.61, and 19.94–20.57 against 19.92.
  `test_jump_tree` prints one reading (half the outlays to date times
  e^{−0.1t}: 24.47 and 20.11).

## Assessment

The method is sound and simple. Convergence is first order, with the
oscillation in the number of steps familiar from binomial trees. At
400 steps, European prices are within 0.006 of Merton. The lattice has
O(n²) nodes per level, so the finite-difference solver gives better
accuracy for the same work on vanilla American options.

The tree's advantages are that any backward-induction claim is a few
lines of code, and that it checks the finite-difference solver
independently. For lognormal jumps the paper proves only that the first
2m cumulants converge, not the prices. Our trees converge to Merton in
every case tested.
