# Standalone VIX models

`qf_vix_standalone` prices VIX futures and options from a model of VIX
itself. There is no SPX side. The parameters are risk-neutral, so the future
is E[VIX_T]. These models fit a VIX term structure and smile directly, but
say nothing about SPX consistency (for that see [VIX_JOINT.md](VIX_JOINT.md)
and [VIX_BOUNDS.md](VIX_BOUNDS.md)).

## Grünbichler–Longstaff

VIX follows a square-root process (Grünbichler and Longstaff, 1996):

    dV = κ(θ − V) dt + σ √V dW.

V_T = cX, where X is noncentral χ² with d = 4κθ/σ² degrees of freedom and
noncentrality λ = v0 e^{−κT}/c, and c = σ²(1 − e^{−κT})/(4κ). With
Q(ν) = P(χ'²(ν, λ) > K/c):

    F = θ + (v0 − θ) e^{−κT},
    E[(V_T − K)^+] = c (d Q(d+2) + λ Q(d+4)) − K Q(d).

Q is a Poisson(λ/2) mixture of regularized upper incomplete gammas
(`gamma_pair`). The sum starts at the Poisson mode and runs both ways. The
volatility of VIX scales with √V, so its lognormal volatility σ/√V falls as
VIX rises. That is CEV with exponent ½: the right tail is thinner than
lognormal, and the VIX smile slopes down. On market data, where the VIX call
wing is steep, this is the model's known weakness.

```fortran
type(gl_vix_parameters) :: m = gl_vix_parameters(v0=18, kappa=3, theta=20, sigma=6)
type(vix_model_result) :: f, c
f = gl_vix_future(m, 0.1_dp)                      ! f%future
c = gl_vix_option(qf_call, m, 22.0_dp, 0.1_dp, 0.03_dp)   ! c%price, present value
```

Both functions are elemental. `gl_vix_valid` requires v0 ≥ 0, κ, θ, σ > 0.

## Log-OU with upward jumps

x = ln VIX mean-reverts, with exponential upward jumps (in the style of
Mencía and Sentana, 2013):

    dx = κ(θ − x) dt + σ dW + J dN,    N ~ Poisson(λ),  J ~ Exp(mean η).

x_T is Gaussian plus an independent jump part, with

    E[e^{iu x_T}] = exp(iu m − u²s²/2) ((1 − iuη e^{−κT}) / (1 − iuη))^{λ/κ},

where m = x0 e^{−κT} + θ(1 − e^{−κT}) and s² = σ²(1 − e^{−2κT})/(2κ). θ is the
long-run level of ln VIX, not of VIX.

- **Future:** the CF at u = −i, which is finite only for η < 1.
- **Options:** the Lewis formula, by the generic `lewis_strip` in `qf_lewis`
  (the SVVJ integrator, made generic).
- **No jumps (λ = 0):** VIX is lognormal, and options are Black-76 on the
  future with volatility s/√T.

The jumps make the call wing heavier than lognormal: the smile slopes up.

```fortran
type(log_ou_vix_parameters) :: m
type(vix_model_result) :: o(2), f
m = log_ou_vix_parameters(v0=18, kappa=3, theta=log(20.0_dp), sigma=0.8_dp, lambda=2, eta=0.1_dp)
f = log_ou_vix_future(m, 0.1_dp)
call log_ou_vix_option_strip([qf_call, qf_put], m, [22.0_dp, 22.0_dp], 0.1_dp, 0.03_dp, o)
```

`log_ou_vix_cf(u, model, T, value, status)` returns the characteristic
function of ln VIX_T for complex u.

## Verification

`test/test_vix_models.f90` checks:

- **GL, three cases.** Futures to 1e−14. Calls against scipy's `ncx2` density
  integrated by quadrature, to 1e−9. Put-call parity to 1e−12. A call at
  expiry, and a call struck far below the distribution (df·(F − K)).
- **Log-OU, three cases.** Futures to 1e−14. Calls against an mpmath
  Gil-Pelaez inversion of the same characteristic function (a different
  inversion formula), to 1e−9. Parity to 1e−11.
- **Log-OU, λ = 0.** Five strikes against Black-76 to 1e−9.
- **Log-OU, η = 1.** Rejected.
