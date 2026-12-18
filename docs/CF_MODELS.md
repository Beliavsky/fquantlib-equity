# Double Heston, NIG, CGMY, Meixner and Kou options

`qf_cf_models` prices European options under five models that are known
through the characteristic function of x = ln(S_T/F). Prices come from the
Lewis formula (`qf_lewis`), and `cfm_calibrate` fits any of the models to
a chain. These are Fortran translations of the R scripts in
`c:\rcode\option_pricing` (`xdouble_heston.r`, `xnig_options.r`, `xcgmy.r`,
`xmeixner.r`, `xkou_double_exponential_jump_diffusion.r`), and they agree
with them to 4e-11 or better.

The parameters are stored in `cfm_model%p`:

| family | parameters | conditions |
|---|---|---|
| `cfm_double_heston` | v01, κ1, θ1, σ1, ρ1, v02, κ2, θ2, σ2, ρ2 | v0, θ ≥ 0, κ, σ > 0, \|ρ\| ≤ 1 |
| `cfm_nig` | α, β, δ | \|β\| < α, \|β + 1\| < α |
| `cfm_cgmy` | C, G, M, Y | C, G > 0, M > 1, 0 ≤ Y < 2 |
| `cfm_meixner` | α, β, δ | \|β\| < π, \|α + β\| < π |
| `cfm_kou` | σ, λ, p, η1, η2 | σ, λ ≥ 0, 0 ≤ p ≤ 1, η1 > 1, η2 > 0 |

## The models

- **Double Heston** (Christoffersen, Heston and Jacobs 2009):

      dS/S = √v1 dW1 + √v2 dW2,  dv_j = κ_j(θ_j − v_j) dt + σ_j √v_j dZ_j,  d⟨W_j, Z_j⟩ = ρ_j dt.

  The two variance factors are independent, so the characteristic
  function is the product of two Heston factors. Each is evaluated in the
  "little trap" form, which stays continuous in the complex plane. A fast
  factor and a slow factor let the level and the skew of the smile have
  separate term structures, which one-factor Heston cannot do.
  - With v02 = θ2 = 0 the model is Heston. The CLI's `heston` is this case.
  - Two factors that share κ, σ and ρ are again Heston, with v0 and θ
    summed.
- **NIG, CGMY and Meixner** are pure-jump Lévy models. Their exponents are:
  - NIG: ψ(u) = δ(√(α² − β²) − √(α² − (β + iu)²))
  - CGMY: ψ(u) = C Γ(−Y)[(M − iu)^Y − M^Y + (G + iu)^Y − G^Y]
  - Meixner: ψ(u) = 2δ[ln cos(β/2) − ln cosh((αu − iβ)/2)]

- **Kou** adds a Brownian part to compound Poisson jumps of intensity λ.
  A jump's log size is Exp(η1) upward with probability p, and −Exp(η2)
  downward otherwise:

      ψ(u) = −σ²u²/2 + λ(p η1/(η1 − iu) + (1 − p) η2/(η2 + iu) − 1).

  With λ = 0 it is Black–Scholes. It is the constant-variance case of
  `qf_heston`'s Bates with double-exponential jumps.

  Each Lévy model (NIG, CGMY, Meixner, Kou) sets x = L_T − T ψ(−i), so that E[S_T] = F. CGMY at Y = 0 is
  variance gamma, with C = 1/ν. At Y = 1 the formula is 0·∞, so the module
  uses its limit, the derivative of the bracket in Y.

  Because the increments are i.i.d., a single distribution fixes every
  maturity's smile, and the skew of x falls like 1/√T. These models fit
  one short expiry well but not a surface.

## Calibration

`cfm_calibrate(family, slices, start, lo, hi, limit)` runs
Levenberg–Marquardt on Black–Scholes implied-volatility residuals.

- **Bounds.** Each parameter is mapped logistically inside its bounds, and
  equal bounds hold a parameter fixed.
- **Bad quotes.** A quote with no market volatility is ignored. A model
  price with no volatility counts as a residual of 1.
- **Slices.** A `cfm_slice` holds the maturity, forward, discount factor,
  kinds, strikes and present values.

## CLI

```
fpm run --profile release cf_calibrate -- chain.txt [heston double_heston nig cgmy meixner kou]
```

The chain file has lines `spot S`, `rate r`, `yield q` and
`option T C|P K price`. For each family the CLI prints the parameters and
the RMS volatility error, then a table of market and model volatilities by
option.

`fixtures/cf_models_chain.txt` is a synthetic S&P-like chain of 45
out-of-the-money options at 5 maturities from 1 month to 2 years. It was
priced by the R double Heston script with a fast and a slow factor
(v01 0.02, κ1 6, θ1 0.012, σ1 0.6, ρ1 −0.8; v02 0.015, κ2 0.4, θ2 0.025,
σ2 0.3, ρ2 −0.5). Fitting each family gives:

| family | RMS vol error | notes |
|---|---|---|
| double Heston | 3.5e-10 | recovers all 10 parameters |
| Heston | 0.0027 | misses the 1-month skew and the 2-year wings by up to 0.7 points |
| CGMY | 0.0127 | M at its upper bound of 100; Y = 1.73 |
| Kou | 0.0139 | down jumps only (p = 0), λ = 0.29, mean jump −16%, σ = 0.14 |
| NIG | 0.0156 | |
| Meixner | 0.0163 | |

The Lévy models are 1.3–1.6 volatility points off on average. Kou's
diffusion term does not change that. With one
distribution for all maturities, they compromise between expiries:
- **1 month:** the smile is too curved. NIG prices the at-the-money option
  at 0.15 against 0.18, and the 89 put at 0.26 against 0.22.
- **2 years:** the smile is too flat. NIG prices the 60 put at 0.20
  against 0.23, and the 148 call at 0.16 against 0.14. Fitted to a single maturity they do much better; to fit
a surface they need a stochastic clock (NIG-CIR, CGMY-CIR), which is not
implemented.

## Verification

`test/test_cf_models.f90` runs in about 30 seconds:

- **Against R.** The R scripts' own examples (S = 100, K = 80–120,
  r = 0.05, T = 1) match within 7e-13 (NIG), 4e-11 (CGMY), 3e-11 (Meixner)
  4e-12 (double Heston) and 5e-14 (Kou).
- **Martingale.** φ(−i) = φ(0) = 1 to 1e-12 for every family, including
  CGMY at Y = 1.
- **Double Heston.** It reduces to `qf_heston`'s Heston prices to 2.5e-14,
  both with a zero second factor and with two factors that share κ, σ
  and ρ.
- **CGMY.**
  - At Y = 0 it matches `qf_variance_gamma` to 1.2e-10.
  - At Y = 1 its price equals the mean of the prices at Y = 1 ± 1e-4 to
    1.9e-7. That gap falls 100-fold from the gap at a step of 1e-3, the h²
    rate expected from curvature in Y.
- **Kou.** With λ = 0 it is Black–Scholes to 4e-14. It matches Bates
  with double-exponential jumps and constant variance to 3e-14.
- **Calibration.**
  - Double Heston recovers its R chain from a perturbed start, all 10
    parameters to 4 digits, in 14 iterations.
  - Heston and the four Lévy models fit that chain at least 100 times
    worse.
  - NIG recovers its own prices to a relative parameter error of 6e-13.
