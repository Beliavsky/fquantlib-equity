# Heston with jumps in the variance (SVVJ) and correlated jumps (SVCJ)

`qf_svvj` adds compound-Poisson jumps to the Heston variance:

    dS/S = (r − q) dt + √v dW1
    dv   = κ(θ − v) dt + σ √v dW2 + dJ,      d⟨W1, W2⟩ = ρ dt

J jumps at rate λ, with exponential sizes of mean η. The variance only jumps up,
so its long-run mean is θ' = θ + λη/κ. With λ = 0 the model is Heston. This is
the variance-jump part of the SVCJ model of Duffie, Pan and Singleton (2000),
which Sepp (2008) used to price VIX options.

**SVCJ.** Three more fields of `svvj_parameters` add correlated price jumps.
Each variance jump Z comes with a log-price jump J ~ N(μ_J + ρ_J Z, δ_J²),
compensated in the drift. All three default to 0, which is SVVJ, so
`svvj_parameters(v0, κ, θ, σ, ρ, λ, η)` still works. With η = 0 the model is
Bates (Heston with Merton jumps). The same routines price both models.

Why it matters for VIX: under Heston, VIX options see only the CIR law of v,
whose right tail is too thin for the upward VIX smile seen in the market (see
[VIX_JOINT.md](VIX_JOINT.md)). Variance jumps fatten that tail directly,
without raising σ, which would distort SPX options.

## Interface

| routine | what it does |
|---|---|
| `svvj_parameters(v0, kappa, theta, sigma, rho, lambda, eta [, mu_j, rho_j, delta_j])` | the model |
| `svvj_valid(model)` | v0, κ, θ, σ > 0, \|ρ\| ≤ 1, λ, η ≥ 0 (no Feller condition); \|μ_J\| ≤ 1, 0 ≤ δ_J ≤ 1, \|ρ_J\| ≤ 10, ηρ_J < 1 |
| `svvj_heston(model)` | the diffusion part as `heston_parameters` |
| `svvj_cf(u, model, T, value, status)` | E[exp(iu ln(S_T/F_T))], Im u ∈ [−1, 0] |
| `svvj_price`, `svvj_price_strip` | SPX European options, Lewis formula |
| `svvj_vix_future(model, T [, horizon])` | E[VIX_T], E[VIX_T²] |
| `svvj_vix_option`, `svvj_vix_option_strip` | VIX options; the strip returns the future too |
| `svvj_variance_laplace(model, T, s)` | E[exp(−s v_T)] |
| `svvj_jump_atom`, `svvj_jump_density` | the law of the jump part of v_T (below) |

## SPX options

The model is affine, so ln φ = A + B v0 + λ ∫₀ᵀ [1/(1 − ηB(s)) − 1] ds, with
Heston's A and B. Writing B(s) = c0(1 − y)/(1 − g y), y = e^(−ds), the jump
integral has a closed form:

    (η c0 / p) [T − (1 − y_T)/d · L(z)],
    p = 1 − η c0,  q = g − η c0,  z = q(1 − y_T)/(1 − g),  L(z) = ln(1 + z)/z.

The identity 1 + z = (1 − ηB_T)(1 − g y_T)/(1 − g) picks L's branch.
Re B ≤ 0 on the strip, so 1 − ηB_T stays in the right half-plane. Heston's
(1 − g y)/(1 − g) is the usual "little trap" form. For |z| < 0.5, L uses
log1p directly.

**Price jumps.** The integrand becomes a/(1 − η(r + B(s))) − 1, with
a = exp(iuμ_J − u²δ_J²/2) and r = iuρ_J. That is (a/(1 − ηr)) times the SVVJ
integrand with the complex η' = η/(1 − ηr), so the closed form above applies.
The compensator −iuλm̄T is added, with m̄ = E[e^J] − 1 =
e^(μ_J + δ_J²/2)/(1 − ηρ_J) − 1, which needs ηρ_J < 1. For the branch,
1 − η'B_T = (1 − η(r + B_T))/(1 − ηr), and both factors lie in the right
half-plane, so their principal logs are continuous.

`svvj_price_strip` uses the 4/2 model's Lewis strip (exp-sinh quadrature, puts
by parity), with the CF replaced.

## The law of v_T

By the branching property of CIR, v_T = X + Y in law:

- **X** is the jump-free Heston variance, a scaled noncentral χ².
- **Y**, independent of X, collects the jumps. Each jump starts its own
  zero-drift CIR.

Integrating over jump times and sizes gives

    E[e^(−sY)] = ((1 + m s)/(1 + η s))^ν,
    m = 2c + η w,  w = e^(−κT),  c = σ²(1 − w)/(4κ),  ν = λη / (κ(η − σ²/(2κ))).

That is the transform of an atom p0 = (m/η)^ν at 0 plus a density:

    f(y) = p0 · ν c' · e^(−y/η) · M(1 − ν, 2, −c' y),     c' = 1/m − 1/η,

where M is Kummer's function. The density is the inverse Laplace transform of
((s + a)/(s + b))^ν.

**Evaluation.** When c' > 0, Kummer's transformation turns M(1 − ν, 2, −c'y)
into e^(−c'y) M(1 + ν, 2, c'y), so the series always has positive terms. Its
term ratio ((n+1)X + νc'y)/((n+1)(n+2)), with X = |c'|y, stays finite at
η = σ²/(2κ), where ν is infinite: νc' = λ(1 − w)/(κm). The log of the atom,
−λ(1 − w)/κ · ln(1 − δ)/(−δ) with δ = (η − σ²/(2κ))(1 − w)/η, is also smooth
there.

## VIX

E[v_s | v_T] = θ' + (v_T − θ') e^(−κ(s−T)), so VIX_T² = α v_T + β, as under
Heston with θ' in place of θ:

    α = (1 − e^(−κτ))/(κτ),     β = θ'(1 − α) + 2λ E[e^J − 1 − J].

VIX² is the log contract, and price jumps add the last term:
2λ(m̄ − μ_J − ρ_J η). They don't change the law of v_T, so they shift β and
nothing else.

**Futures.** E√Z = π^(−1/2) ∫₀^∞ (1 − E e^(−u²Z))/u² du, by tanh-sinh, as in
`cir_expected_sqrt`. The Laplace transform of Z multiplies the CIR transform
by the jump factor.

**Options.** These are priced as puts, with calls following by parity with the
future:

    put = 100·df·[p0 H(0) + ∫₀^y0 f(y) H(y) dy],   y0 = (k² − β)/α,

where H(y) is the Heston VIX put with β + αy in place of β (`cir_option_sqrt`).

**Why puts.** H_put vanishes for y ≥ y0, so the y-range is finite. Each H_put
integrates over (0, x*), which puts the CIR density's singularity at v = 0
(when 2κθ < σ²) on an endpoint. Calls priced directly are much slower:

- The call's H is not smooth at y0, where the payoff kink reaches v = 0.
- Near y0 the inner integral starts just to the right of the singularity, and
  tanh-sinh refines it to its last level.

The direct-call version took about 1 s per strike. Puts take about 10 ms.

The y integral is split at y0 − E[X], where H bends most. Nodes whose weight
times k is below 1e−17 of the future are skipped. The inner tolerance is
1e−11, and the outer one is 1e−11 relative with a floor of 1e−14 of the
future.

`cir_option_sqrt` gained an optional `tolerance` (default 1e−12, as before)
and an absolute stopping floor of 1e−15 of max(k, √(αE v + β)). Deep
out-of-the-money puts of ~1e−14 have no relative accuracy left, and before
this change they returned status 6.

## Joint SPX + VIX fit

`fit_svvj_spx_vix` and `svvj_spx_vix_residuals` in `qf_vix_joint` follow the
4/2 pattern: seven parameters, a log scale for all but ρ, and futures shared
with option strips. There is no Feller face, because the model is valid on the
whole box.

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- svvj < fixtures/vix_joint_skewed_svvj.txt
```

On the skewed market of [VIX_JOINT.md](VIX_JOINT.md), starting from the
generating Heston model with λ = 1, η = 0.05:

| model, joint fit | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|
| Heston | 7.1e−4 | 5.2e−3 | 0.0193 |
| 3/2 | 1.8e−3 | 8.2e−3 | 0.0089 |
| 4/2, 3/2-basin start | 2.0e−3 | 9.2e−3 | 0.0066 |
| **SVVJ** | 1.4e−3 | 2.2e−3 | **0.0050** |

The fitted parameters are v0 = 0.0501, κ = 5.04, θ = 0.0137, σ = 0.371,
ρ = −0.99 (at its bound), λ = 0.63 and η = 0.25. That is a rare, large jump:
about once in 19 months, the variance rises by 0.25 on average, which takes
volatility from 22% to 55%. The long-run variance θ' = 0.0453 matches the
generator's θ = 0.045.

The SPX-only fit returns the generating Heston model, with λ and η at their
lower bounds. It ends with status 5 (rank deficient), because SPX alone can't
see the jumps.

Implied volatilities of the VIX options:

| T | K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|---|
| 0.05 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.05 | joint SVVJ | 0.81 | 0.85 | 0.98 | 1.20 | 1.47 |
| 0.05 | joint Heston | 1.13 | 1.07 | 1.01 | 0.96 | 0.91 |
| 0.13 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.13 | joint SVVJ | 0.84 | 0.89 | 0.97 | 1.07 | 1.21 |

The SVVJ smile slopes up at both expiries, and at T = 0.13 it is within 0.07
of the quote everywhere. At T = 0.05 the call wing is too steep. One jump
distribution has to serve both expiries, and short-dated VIX options see the
jumps' size more than their frequency.

**Speed.** One residual evaluation over this fixture takes a fraction of a
second. The CLI's two fits, 30 iterations in all, take 14 s with OpenMP on
8 cores, against 82 s for 3/2 and minutes for 4/2.

With only variance jumps, ρ ends at −0.99: the whole SPX skew has to come from
the diffusion.

### SVCJ

`fit_svcj_spx_vix` fits all ten parameters (v0, κ, θ, σ, ρ, λ, η, μ_J, ρ_J,
δ_J). δ_J is on a log scale, and μ_J and ρ_J are linear. Trial points with
ηρ_J ≥ 1 are rejected. `svvj_spx_vix_residuals` prices any of the models.

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- svcj < fixtures/vix_joint_skewed_svcj.txt
```

**Staged fit.** Ten parameters fitted at once depend on the start. From a
generic start (the generating Heston model with λ = 1, η = 0.05, μ_J = −0.05,
ρ_J = −0.5, δ_J = 0.05), `fit_svcj_spx_vix` stopped with status 6 after 16
iterations, at VIX-option rmse 0.0106. That is worse than SVVJ, a model SVCJ
contains.

`fit_svcj_staged(spx, futures_maturity, futures_price, vix, start, lower,
upper, weights [, max_iterations, price_jump_starts])` chains three fits:

1. Heston, from start's diffusion part.
2. SVVJ, from the Heston fit with start's λ and η.
3. SVCJ, from the SVVJ fit with start's price jumps, and again with each column
   (μ_J, ρ_J, δ_J) of `price_jump_starts(3, :)`. The best is kept.

Starts are clipped into the bounds. Price-jump starts with ηρ_J ≥ 1 are
skipped. The `svcj_staged_result` holds all three stages (`heston`, `svvj`,
`svcj`), `svcj_start` (1 for start's price jumps, 1 + k for column k) and the
total `evaluations`. A stage that fails leaves the later ones invalid.

In `svcj` mode the CLI runs the staged fit. Extra `start` lines add price-jump
starts; only their last three values are read. It prints `_heston` and `_svvj`
rows for each fit before the final SVCJ rows, which end with `start`.

The fixture has the generic start above, plus a second price-jump start
(−0.01, −0.1, 0.01). The joint fit's three stages:

| stage | status | iterations | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|
| Heston | 0 | 9 | 7.1e−4 | 5.2e−3 | 0.0193 |
| SVVJ | 0 | 12 | 1.4e−3 | 2.2e−3 | 0.0050 |
| **SVCJ** (start 1) | 5 | 83 | 9.5e−4 | 1.5e−3 | **0.0043** |

That is the same minimum a hand-picked start from the SVVJ solution reached,
and SVCJ improves all three blocks over SVVJ. Status 5 means rank deficient: θ and δ_J are at their lower bounds. The fitted
parameters are v0 = 0.0396, κ = 4.92, θ = 0.001\*, σ = 0.427, ρ = −0.53,
λ = 0.81, η = 0.19, μ_J = −0.145, ρ_J = 0.16 and δ_J = 0.001\*. Price jumps of
about −13% now carry part of the skew, and ρ comes off its bound. θ' = 0.033
comes almost entirely from the jumps. VIX implied volatilities:

| T | K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|---|
| 0.05 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.05 | joint SVCJ | 0.80 | 0.87 | 1.01 | 1.21 | 1.45 |
| 0.13 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.13 | joint SVCJ | 0.81 | 0.89 | 0.98 | 1.08 | 1.19 |

**SPX only.** These SPX quotes come from pure Heston, so they can't identify
the jumps. Fitted directly from the generic start, the SPX-only SVCJ fit ran
its 100 iterations and ended with status 6. Staged, it starts at the Heston
optimum and stops after 13 iterations, with SPX rmse 1.6e−11 and status 5.

The whole CLI run (two staged fits, the joint one with two SVCJ starts) takes
about 5 minutes with OpenMP on 8 cores. Most of that is the 83-iteration SVCJ
stage.

**Limits.** Ten parameters on 40 quotes are not all identified: θ and δ_J end
at their bounds. Staging makes the fit independent of a hand-picked start, but
it can still miss a better basin that no start leads to.

## Verification

`test/test_svvj.f90` checks:

- **CF.** Against mpmath, which integrates λ∫[1/(1 − ηB(s)) − 1] ds
  numerically, at 10 points (T = 0.5 and 2, Im u from −0.2 to −1, Re u up
  to 40), to 1e−13 relative. Also φ(−i) = 1.
- **Heston limit.** With λ = 0, SPX strips agree with `heston_price_strip` to
  1e−8. VIX futures agree with `heston_vix_future` to 1e−12 and E[VIX²] to
  1e−13. VIX options agree with `heston_vix_option_strip` to 1e−13.
- **Jump law.** The atom and density are checked against mpmath's `hyp1f1`,
  without Kummer's transformation, at four (η, T) pairs. One of them has η
  within 1e−16 of σ²/(2κ), where ν ≈ 1e15. Tolerances are 1e−13 for the atom
  and 1e−12 for the density. η = σ²/(2κ) exactly gives the same density.
  Total mass is 1 to 1e−12, and the Laplace transform from the density matches
  `svvj_variance_laplace` to 1e−12.
- **Monte Carlo.** Exact simulation draws noncentral χ² transitions between
  jump times (4e6 paths) for v0 = 0.04, κ = 3, θ = 0.03, σ = 0.5, λ = 2,
  η = 0.05. VIX futures and calls and puts at 15, 20, 25 and 35, at T = 0.13
  and 0.5, all agree within 4 standard errors.
- **Parity and edges.** A model below Feller (2κθ/σ² = 0.36) with strong jumps
  (λ = 5, η = 0.08) gives VIX put-call parity to 1e−12 of the future, from
  strike 8 to 80. Its SPX strip prices, with parity to 1e−9 of spot. A
  negative η is invalid.

SVCJ checks (μ_J = −0.05, ρ_J = −1.5, δ_J = 0.07 on the same model):

- **CF.** Against mpmath at the same 10 points, to 1e−12 relative. Also
  φ(−i) = 1.
- **Log contract.** E[VIX²] at maturity 0 equals (2/τ)E[−ln(S_τ/F_τ)] from
  the CF's derivative at 0 (central differences), to 1e−8. This checks the
  β shift.
- **Bates limit.** η = 0, ρ_J = 0 matches `bates_price_strip` to 1e−7.
- **Validity.** ηρ_J ≥ 1 is invalid.

`test/test_vix_joint.f90` adds an SVVJ market with the same layout as the 4/2
one: two SPX expiries of five strikes, two futures and four VIX options, from
(0.04, 3, 0.03, 0.5, −0.7, 2, 0.05). Residuals vanish there. From a start about
10% off, the fit reaches rmse < 1e−6, and θ + λη/κ to 1e−3. A start with λ < 0
is rejected. An SVCJ market of the same layout (truth with ρ = −0.5,
μ_J = −0.04, ρ_J = −1, δ_J = 0.05) gives zero residuals. Fifteen iterations
from about 10% off lower the rmse by more than 100 times, and a start with
ρ_J = 25 is rejected. A staged fit from a generic start, with two extra
price-jump starts and 15 iterations per stage, runs all three stages. Each
stage improves on the one before: rmse 9.3e−4 (Heston), 6.9e−4 (SVVJ) and
6.0e−4 (SVCJ). The test asks for SVCJ below 0.8 of Heston, and checks
`svcj_start` and the evaluation count.
