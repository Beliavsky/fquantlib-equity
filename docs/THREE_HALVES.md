# The 3/2 stochastic volatility model

`qf_three_halves` prices SPX options, VIX futures and VIX options under the
3/2 model (Heston 1997, Lewis 2000, Carr and Sun 2007, Drimus 2012):

```
dS/S = (r − q) dt + √v dW₁
dv   = κ v (θ − v) dt + ε v^{3/2} dW₂,     d⟨W₁, W₂⟩ = ρ dt
```

Compared with Heston:

- **Mean reversion** speeds up when variance is high: the drift is quadratic.
- **Vol-of-vol** is ε√v, so it rises with the variance level.

The second property makes the VIX smile slope **upward**, as it does in the
market. Heston's VIX smile slopes down for any parameters (see
[VIX_FUTURES.md](VIX_FUTURES.md)).

The model works because X = 1/v is a CIR process:

```
dX = (κ + ε² − κθ X) dt − ε √X dW₂
```

It has 4 + 4κ/ε² > 4 degrees of freedom. So X never reaches zero, v never
explodes, and E[1/X] is finite.

Parameters are `three_halves_parameters(v0, kappa, theta, epsilon, rho)`. They
are valid when v0 > 0, ε > 0, κ ≥ 0, θ ≥ 0, |ρ| ≤ 1 and
κ − ρε + ε²/2 > 0. The last condition keeps the forward a martingale.

## SPX options

`three_halves_cf(u, model, maturity, value, error, status)` returns the
characteristic function of ln(S_T/F_T) for complex u with −1 ≤ Im u ≤ 0. The
closed form is due to Lewis:

```
φ(u) = Γ(γ − α)/Γ(γ) · w^α · M(α, γ, −w)
w = 2/(ε² y),   y = v₀ (e^{κθT} − 1)/(κθ)
p = −κ + iερu,  q = (iu + u²)/2,  b = ½ − p/ε²
α = −b + √(b² + 2q/ε²),           γ = 2(α + 1 − p/ε²)
```

Here M is Kummer's confluent hypergeometric function.

**Why M is hard to evaluate.** For the u values needed to price short-dated
options, α and γ reach magnitudes in the hundreds and have large imaginary
parts. The textbook integral for M then cancels by about e^{π|Im α|/2}, which
is past 10¹⁸ when pricing near-term options.

**What the code does instead.** After one integration by parts, with a = α and
c = α + 2b:

```
φ = w^a/Γ(a+1) ∫₀¹ t^a e^{−wt} (1−t)^{c−1} (w(1−t) + c) dt
```

That integral runs along two straight segments, 0 → t* → 1, through the saddle
point t* of the integrand, where the integrand doesn't oscillate. Each segment
uses nested tanh-sinh quadrature, which also absorbs the endpoint behaviour at
t = 0 and t = 1.

- **Why any corner works.** Any path from 0 to 1 that avoids the cuts t ≤ 0
  and t ≥ 1 gives the same value. A corner with nonzero imaginary part
  satisfies that, whatever its real part.
- **An earlier bug.** One version clamped the corner's real part into
  [0.05, 0.95]. That moved the path off the saddle whenever the saddle lay near
  0, which happens for small ε and v0, and it returned wrong values flagged as
  unconverged. The clamp is gone.
- **log Γ.** `complex_log_gamma` uses Stirling's series after shifting the real
  part to at least 15.

`kummer_integral(a, c, w, shift, value, error, status)` is public: the 4/2
model in [FOUR_TWO.md](FOUR_TWO.md) uses it with its own a, c and w. Two
additions came with that, and neither changes a 3/2 value (the 702-point stress
set still agrees with mpmath to 4.7e−14):

- **End stretching.** When Re a < 0 or Re c < 1, the integrand is singular at
  t = 0 or t = 1, like t^a or (1 − t)^{c−1}. The tanh-sinh map is then raised
  to the power q = 1/(Re a + 1) or 1/Re c (at most 1e4; the cap was 50 until
  4/2 fits near the Feller boundary needed c ≈ 0.004), which makes the
  singularity integrable to full accuracy. The logs of t, 1 − t and the
  Jacobian enter the exponent directly, because t^q can underflow when the
  integrand does not. With c = 0.037 that once returned NaN.
- **Corners off the strip.** A saddle with Re t* outside (0, 1) and a small
  imaginary part would run the path along a cut. The straight path 0 → ½ → 1
  is used instead. Near-Feller 4/2 cases with complex a ≈ 0.025 needed this.
  The 3/2 saddles, well off the real axis, are unaffected.

**Option prices.** `three_halves_price_strip` prices one expiry by the Lewis
formula:

```
call = df (F − √(FK)/π ∫₀^∞ Re[e^{iuk} φ(u − i/2)]/(u² + ¼) du),   k = ln(F/K)
```

Puts come from put-call parity. On the line u − i/2, q = (u² + ¼)/2 is real
and positive. Each u node evaluates φ once, for every strike. The u integral
uses exp-sinh, u = U e^{(π/2) sinh t} with U = 1/√(T max(v₀, θ)). The step
halves until every strike changes by less than `tolerance` (default 1e−9) of
the larger of forward and strike. A nine-strike strip takes about 20 ms with
181 evaluations of φ. `three_halves_price` is the elemental single-option form.

The truncation point t_max is the first step where the integrand bound drops
below 1e−3·tolerance, confirmed half a step further out. If φ fails at that
confirming probe, where it has underflowed anyway, the tail counts as
negligible. A φ failure inside the range gives `qf_no_convergence`.
`qf_invalid` is reserved for bad inputs.

## VIX

Without jumps, VIX_T² = 10⁴/τ · E[∫_T^{T+τ} v_s ds | v_T], which depends only
on v_T. Given v_T = v:

```
E[v_s | v] = E[1/X_s] = (1/(2c_s)) ∫₀¹ t^n e^{−μ(1−t)} dt
c_s = ε²(1 − e^{−κθs})/(4κθ),   μ = e^{−κθs}/(2 v c_s),   n = 2κ/ε²
```

**E[v_s | v].** `three_halves_expected_variance` evaluates the t-integral in
one of two ways:

- for μ ≥ max(n, 0) + 60, as the asymptotic series (1/μ) Σ_k (−n)_k/μ^k,
  stopped at its smallest term;
- otherwise, as a Poisson(μ) mixture summed outward from its mode.

The series diverges, and its smallest term is about e^{−(μ − max(n, 0))}. The
old switch at μ ≥ n + 40 was fine for the 3/2 model, where n = 2κ/ε² > 0. The
4/2 model calls the same routine (`chi2_reciprocal_integral`) with n as low as
−1, and at μ ≈ 39 the smallest term was 1e−16: the sum never met its 1e−17
stopping test, its terms grew without bound, and the result was NaN. The 3/2
stress set is unchanged by the new threshold (worst error 4.7e−14).

**VIX²(v).** `three_halves_vix_squared` integrates over s with nested
tanh-sinh, using the substitution s = expm1(r)/A with A = ε²v + κθ + 1/τ.
That resolves the boundary layer of width 1/(ε²v) near s = 0, which appears
when variance is high. With 32 Gauss–Legendre nodes in s, the relative error
was still 4e−6 there.

**Futures.** `three_halves_vix_future` integrates VIX_T against the
noncentral chi-square law of X_T. It uses `noncentral_chi2_density`, now shared
with the Heston VIX code in `qf_vix_futures`. E[VIX_T²] comes separately from
the tower property: 10⁴/τ times ∫_T^{T+τ} E[v_s] ds.

**Options.** `three_halves_vix_option_strip` prices one expiry's calls and
puts. VIX_T falls as X_T rises, so each strike splits X at the root of
VIX = K, found by bisection in ln X. Calls integrate below the root and puts
above it. A strike below the VIX floor 100√(VIX²(v → 0)) is priced from the
futures price.

**The interpolation table.** VIX²(v) doesn't depend on maturity, and ln VIX²
is smooth in ln v. Each call therefore builds a Chebyshev interpolant of it:

- **Range:** the v_T values within 12 standard deviations of the law of X_T.
- **Degree:** Chebyshev–Lobatto points nest, so the degree doubles from 16
  until the interpolant matches direct quadrature to 1e−12 at seven points
  between the nodes. Degree 64 is typical.
- **Outside the range:** VIX² is computed directly, and nodes whose weight
  times density is below 1e−19 are skipped.

A futures price takes about 10 ms and a five-strike option strip about 13 ms
at -O2. Pricing every node directly took 40–50 ms and 30 ms per option.

## Verification

`test/test_three_halves.f90` checks the components against high-precision and
independent references:

| quantity | reference | agreement |
|---|---|---|
| φ(u) at 5 points, two models, T = 0.02 and 0.5, \|u\| up to 200 | mpmath `hyp1f1`, 30 digits | 1e−12 (typically 1e−14) |
| φ(−i) = 1 (martingale) | exact | 1e−13 |
| SPX calls, K = 80, 100, 120 | Lewis integral in mpmath | 3e−13 |
| SPX put-call parity with carry | exact | 1e−9 of spot |
| E[v_s \| v], VIX²(v) | mpmath | 1e−13, 1e−12 relative |
| VIX future and 10 options | SciPy `ncx2.pdf` and adaptive `quad` | 2e−13 |
| VIX put-call parity | exact | 1e−11 |
| E[VIX_T²] | −2·10⁴/τ (m(T+τ) − m(T)), m(t) = E ln(S_t/F_t) from φ′(0) | 1e−8 |

The last row ties the two halves of the model together. The characteristic
function, through Kummer's M, and the CIR expectation of 1/X are independent
formulas. Without jumps they must give the same expected integrated variance.

**Further checks, run outside the test suite:**

- **Monte Carlo.** 200,000 paths, with exact noncentral chi-square transitions
  for X, ∫√v dW₂ recovered from Itô's formula for ln v, and conditional
  Black–Scholes. The CF prices 20.599, 5.352 and 0.283 match within 1.5
  standard errors.
- **Stress test.** On 702 random points, κ ∈ [0.3, 50], ε ∈ [0.5, 20],
  ρ ∈ [−0.99, 0.5], T ∈ [0.003, 3] and u up to 1.2 times the pricing range,
  the largest error against mpmath is 4.6e−14.
- **The VIX smile slopes up.** With v0 = 0.04, κ = 20, θ = 0.05, ε = 6,
  ρ = −0.8 and T = 0.1, Black-76 implied volatility rises from 0.42 at
  K = 12 to 0.74 at K = 45.

## Joint SPX + VIX fit

`fit_three_halves_spx_vix` in [VIX_JOINT.md](VIX_JOINT.md) fits the model to
SPX options, VIX futures and VIX options together, with the same optimizer and
residual blocks as the Heston fit. The `three_halves` mode of the
`vix_joint_fit` CLI runs it.

The fit moves v0, κ, θ and ε on a log scale. On short-dated quotes only κθ is
well determined, and in log coordinates the κθ = const valley is a straight
line the optimizer can follow.

## Not included

- **Jumps (3/2 plus jumps, Baldeaux and Badran 2014).** With jumps, VIX² no
  longer equals expected integrated variance.
- **The 4/2 model (Grasselli 2017).**
- **Greeks.**
- **Forward-starting or time-dependent parameters.**
