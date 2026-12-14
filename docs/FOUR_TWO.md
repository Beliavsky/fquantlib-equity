# The 4/2 stochastic volatility model

`qf_four_two` prices SPX options, VIX futures and VIX options under the 4/2
model of Grasselli (2017):

```
dS/S = (r − q) dt + (a √v + b/√v) dW₁
dv   = κ (θ − v) dt + σ √v dW₂,          d⟨W₁, W₂⟩ = ρ dt
```

v is a CIR process. The instantaneous variance is a²v + 2ab + b²/v:

- **Heston** is the b = 0 case, with variance a²v. The term is large when v is
  large.
- **3/2** is the a = 0 case, with variance b²/v. The term is large when v is
  small, and its vol-of-vol rises with the variance level, which makes the VIX
  smile slope up.
- With both terms present, the variance never falls below 4ab. So the VIX has a
  floor of 200√(ab) points.

Grasselli's argument for the model is that the Heston term gives short-dated
SPX skew and the 3/2 term gives the VIX smile. The joint SPX + VIX fit below
tests that.

Parameters are `four_two_parameters(v0, kappa, theta, sigma, rho, a, b)`.
`four_two_valid` accepts them when:

- v0, κ, θ and σ are positive, |ρ| ≤ 1, a ≥ 0, b ≥ 0 and a + b > 0;
- when b > 0, also 2κθ > σ² (Feller, so 1/v stays integrable) and
  2(κθ + ρσb) > σ², which keeps the forward a martingale.

With b = 0 neither Feller condition is needed, as in Heston.

The limits are mapped exactly:

| limit | equivalent model |
|---|---|
| b = 0 | Heston (a²v0, κ, a²θ, aσ, ρ) |
| a = 0 | 3/2 for b²/v: v0 = b²/v0, κ' = (κθ − σ²)/b², θ' = κ/κ', ε = σ/b, ρ' = −ρ |

## SPX options

`four_two_cf(u, model, maturity, value, error, status)` returns the
characteristic function of ln(S_T/F_T) for complex u with −1 ≤ Im u ≤ 0. It
comes from three steps: Girsanov removes the ρ terms, Bessel-index change
handles 1/v, and a noncentral chi-square moment gives a Kummer function:

```
g  = (iu + u²(1 − ρ²))/2,   c₁ = iuρa/σ,   c₂ = iuρb/σ
μ  = g a² − iuρaκ/σ,        ν = g b² + iuρ(b/σ)(κθ − σ²/2)
x  = 4v0/σ²,   n = 2κθ/σ² − 1,   j = √(n² + 8ν/σ²)   (j = n when b = 0)
A  = √(κ² + 2μσ²),   λ = −c₁σ²/4,   D = (A − κ)/4
e  = e^{−AT},   den = ½[(A + κ) + (A − κ)e] + 2λ(1 − e)
s  = (n − j)/2 + c₂,   Z = x e A² / (2(1 − e) den)
φ  = exp(log p) · Γ(c + 1)/Γ(α + c + 1) · M(α, α + c + 1, −Z),   α = −s, c = j + s
```

Here log p collects the elementary factors. Its full form is in the source.
M is evaluated as the 3/2 code does it, by `kummer_integral` in
`qf_three_halves` (see [THREE_HALVES.md](THREE_HALVES.md)): an integral along
two segments through the saddle, with tanh-sinh on each. Near the Feller
boundary, α + 1 and c come close to 0, and the integrand is singular at both
ends. `kummer_integral` stretches the quadrature map there. Before that change,
3 of 1580 stress points failed. All branches are principal: a sweep of 2525
random models along the Lewis line found Re(den)/|den| ≥ 0.2 and no jumps in
log den or √.

**Option prices.** `four_two_price_strip` prices one expiry by the Lewis
formula, as in the 3/2 strip. The u integral is exp-sinh with
U = 1/√(T·max(var₀, var_θ)), where var₀ and var_θ are the instantaneous variance
at v0 and at θ. A nine-strike strip takes about 25 ms with 181 evaluations of
φ. `four_two_price` is the elemental single-option form.

## VIX

Without jumps, VIX_T² = 10⁴/τ · E[∫_T^{T+τ} (a²v_s + 2ab + b²/v_s) ds | v_T].
Given v_T = v:

```
a² part:  a²(θτ + (v − θ)(1 − e^{−κτ})/κ)
2ab part: 2abτ
b² part:  b² ∫₀^τ E[1/v_s | v] ds,
          E[1/v_s | v] = J(2κθ/σ² − 2, v e^{−κs}/(2c_s)) / (2c_s),   c_s = σ²(1 − e^{−κs})/(4κ)
```

J is `chi2_reciprocal_integral` from the 3/2 code. The s-integral uses nested
tanh-sinh with s = expm1(r)/A and A = σ²/v + κ + 1/τ, to tolerance 1e−13.
`four_two_vix_squared` returns VIX²(v), and `four_two_expected_variance`
returns the a²-and-2ab part of E[variance] at one horizon.

**VIX is U-shaped in v** when a and b are both positive. It is high at small v
(the b²/v term) and at large v (the a²v term). So a strike above the floor is
crossed twice.

**Futures.** `four_two_vix_future` integrates VIX_T against the noncentral
chi-square law of v_T, with v_T = c_T χ'²(2κθ/σ², v0 e^{−κT}/c_T). It uses
tanh-sinh in z = v_T/c_T. VIX(v) comes from a Chebyshev table of ln VIX² in
ln v, accurate to 1e−12 and built once per expiry. The table spans the law's
mean ± 12 standard deviations, floored at 10⁻⁴ of the mean. E[VIX_T²] comes
from the tower property, without the table. One future takes about 15–25 ms.
b = 0 calls the Heston VIX future.

**Options.** `four_two_vix_option_strip` prices one expiry's calls and puts
from the same table:

1. Find the minimum of VIX(z) by a 41-point scan in ln z over the table's range,
   then golden section. If VIX never rises again inside the range, there is no
   upper branch.
2. For a strike at or below the minimum, the call is df·(F − K) and the put is
   0.
3. Otherwise, find the crossings z₁ < z_min < z₂ by expansion and bisection.
   A crossing beyond the table's range is not located. The put then runs to
   0 or ∞ on that side, where the law has no mass.
4. Puts integrate over (z₁, z₂), calls over (0, z₁) and (z₂, ∞). Each piece
   uses tanh-sinh.

A six-strike strip takes about 40 ms, including its future. Calls and puts
satisfy parity to 1e−13. Restricting the crossing search to the table's range
took the strip from about 90 ms to about 40 ms. Before that change, it also
fixed a 1e−9 parity error that came from bisecting far out in the tail.

## Verification

`test/test_four_two.f90` checks:

- **CF against mpmath.** mpmath's hyp1f1 at 30 digits, at five points to
  1e−12. They include a short-dated point at u = 48 and a near-Feller point
  where α + 1 and c are small and complex. φ(−i) = 1 at a point where c = 0.037.
- **Limits.**
  - a = 0 matches `three_halves_cf` to 1e−13. Prices, VIX futures and VIX
    options match the 3/2 pricers.
  - b = 0 matches `heston_price` and the Heston VIX future.
- **SPX prices** against the Lewis integral in mpmath, to 1e−10; the
  measured difference is 1.3e−13. Also put-call parity with carry, and scalar
  against strip.
- **VIX² and futures** against SciPy, to 1e−12 relative.
- **A high floor.** Model A has a floor of 40 points. Strikes below it give
  forward calls and zero puts, and K = 45 satisfies parity.
- **A low floor with two crossings.** Model L is (0.03, 3, 0.04, 0.3, −0.8,
  0.9, 0.003), with a floor of about 10.4 points. Its T = 0.2 future, and its
  calls and puts at K = 10 to 45, match SciPy to 1e−9. The SciPy reference
  uses `ncx2` with crossings found by brentq. The measured differences are
  about 1e−15.
- **Input checks.** An invalid model, a negative maturity and a negative VIX
  strike are rejected.

Other checks, not in the test suite:

- **Stress test.** 1580 random CF points (T from 0.01 to 3, near-Feller models
  and |u| up to 200) agree with mpmath to 4.4e−13, with no failures.
- **Monte Carlo.** 200k paths and 500 steps price model A's SPX calls within
  one standard error.

## Joint SPX + VIX fit

`fit_four_two_spx_vix` in `qf_vix_joint` fits all seven parameters (see
[VIX_JOINT.md](VIX_JOINT.md)):

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- four_two < fixtures/vix_joint_skewed_four_two.txt
```

The fixture is the skewed market from VIX_JOINT.md. SPX options and futures
come from a Heston model, and the VIX options carry an upward smile.

**The sign of ρ.** Total volatility is a√v + b/√v. It rises with v only where
av > b, so one ρ gives the two terms opposite leverage. In the a = 0 limit ρ
maps to −ρ, as in the table above, so a 3/2 fit with ρ = −0.99 is a 4/2 model
with ρ = +0.99. That puts two basins far apart:

- **Heston basin.** Starting at (0.03, 1.5, 0.06, 0.4, −0.4, 1, 0.02), the fit
  stalls. The SPX-only fit reaches an SPX rmse of only 3.6e−3 of spot, ten
  times worse than 3/2. The generating Heston model breaks Feller
  (2κθ = 0.225 < σ² = 0.49). That ratio does not change with a, so no 4/2 model
  with b > 0 can come near it, and b = 0 can't be reached from inside.
- **3/2 basin.** The fixture starts from the 3/2 SPX-only fit, mapped with
  b = 0.2: (0.866, 1.62, 2.57, 2.04, 0.95, 0.01, 0.2).

| model, fit | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|
| Heston, joint | 7.1e−4 | 5.2e−3 | 0.0193 |
| 3/2, joint | 1.8e−3 | 8.2e−3 | 0.0089 |
| 4/2, SPX only | 3.2e−4 | 0.091 | 0.0300 |
| 4/2, joint | 2.0e−3 | 9.2e−3 | 0.0066 |

The joint 4/2 fit is (v0, κ, θ, σ, ρ, a, b) = (0.118, 0.05\*, 10.0\*, 0.761,
0.733, 0.0286, 0.0680), where \* marks a bound. It stops with status 6 after
50 iterations: no trial step lowers the objective. As with 3/2, only κθ = 0.50
is identified, and κ and θ run to their bounds. The SPX-only fit ends rank
deficient (status 5), with a = 0.004, which is 3/2 to working precision.

The small Heston term buys a 26% lower VIX-option error than 3/2 and a steeper
smile, for slightly worse SPX:

| T | K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|---|
| 0.05 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.05 | joint 4/2 | 0.91 | 1.01 | 1.10 | 1.17 | 1.24 |
| 0.05 | joint 3/2 | 0.93 | 1.00 | 1.06 | 1.11 | 1.17 |
| 0.13 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.13 | joint 4/2 | 0.80 | 0.89 | 0.96 | 1.01 | 1.07 |
| 0.13 | joint 3/2 | 0.83 | 0.89 | 0.93 | 0.97 | 1.01 |

It does not keep Heston's SPX fit and add 3/2's VIX smile on these data. The
Heston term would need the opposite ρ and the opposite side of the Feller
boundary. On market data, where Heston fits usually break Feller too, try both
basins.

The CLI's two fits take about 54 s with OpenMP on 8 cores; the Heston-basin
start took about 4 minutes.

## Reference

Grasselli, M. (2017). The 4/2 stochastic volatility model: a unified approach
for the Heston and the 3/2 model. *Mathematical Finance* 27(4), 1013–1034.
