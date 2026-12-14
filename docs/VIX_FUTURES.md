# VIX futures

`qf_vix_futures` prices a VIX futures contract in two ways:

- **Model-free**, from the SPX forward variance and a strip of VIX options.
  This also gives the classical upper bound.
- **Under Heston**, as E[VIX_T] by one-dimensional quadrature.

```sh
fpm run --profile release vix_futures < fixtures/vix_futures_replication.txt
fpm run --profile release vix_futures < fixtures/vix_futures_heston.txt
```

## Model-free replication

The futures price F at expiry T satisfies (Carr and Wu 2006; Hülsbusch and
Kraftschik 2017, Theorem 1)

  F² = E[VIX_T²] − Var(VIX_T).

**E[VIX_T²]** is 10⁴ times the forward variance of SPX between T and T + 30 days:

  fv = [(T+τ) σ²(T+τ) − T σ²(T)] / τ.

`vix_forward_variance(t1, var1, t2, var2)` computes it from two annualized
variances. Get σ²(T) and σ²(T+τ) from SPX strips with `vix_term`, and
`vix_constant_maturity` when the horizons fall between listed expiries (see
[VIX.md](VIX.md)). The upper bound 100·√fv follows from Jensen's inequality.
It is the classical bound in Guyon, Menegaux and Nutz.

**Var(VIX_T)** comes from out-of-the-money VIX options. For any strike K*,
put-call parity gives

  Var(VIX_T) = 2e^{rT} [∫₀^{K*} P dK + ∫_{K*}^∞ C dK] − (F − K*)².

This identity holds because (x − F)² = 2∫(K − x)⁺ dK over K < F plus 2∫(x − K)⁺ dK over K > F, and
P − C = e^{−rT}(K − F). Substituting into F² = E[VIX_T²] − Var(VIX_T) makes the
equation **linear** in F:

  F = (10⁴ fv − 2e^{rT} S + K*²) / (2K*),

where S is the strike sum. No iteration is needed.

`vix_futures_replication(forward_variance, maturity, rate, strike, call, put)`
works as follows:

- Strikes strictly increase. Premiums are present values in index points.
- K* is the largest strike at or below the VIX options' parity forward. The
  parity forward uses the strike with the smallest |C − P|, with ties going to
  the lowest strike.
- S = Σ ΔK·Q, where Q is the put below K*, the call above K*, and their
  average at K*. ΔK uses Cboe's rule over the strikes supplied.
- The result also returns `parity_forward`. VIX options are European and
  settle on the same value as the futures contract, so the parity forward is
  the VIX market's own futures price. The gap between `price` and
  `parity_forward` measures how far the SPX and VIX option markets disagree.

On status:

- `qf_outside_bounds` (2) means the implied Var(VIX_T) or the price is
  negative, i.e. the inputs are inconsistent. The values are returned
  unclipped.
- `qf_invalid` (1) means malformed input.

Truncating the strike range understates Var(VIX_T), so it overstates F.

**Synthetic check.** In `fixtures/vix_futures_replication.txt`, VIX_T is
lognormal with mean 20, volatility 90% and T = 0.1. The quotes are Black-76
on 2–120 in 0.5 steps. The run gives F = 19.99896, a parity forward of
20.00000, Var = 33.790 against the exact 33.748, and an upper bound of 20.8266.

## Heston

Under Heston with continuous monitoring and no jumps,

  VIX_T² = a v_T + b,  a = (1 − e^{−κτ})/(κτ),  b = θ(1 − a),

and v_T is a scaled noncentral chi-square. ρ does not enter.
`heston_vix_future(model, maturity [, horizon])` returns E[VIX_T] in index
points, E[VIX_T²], their difference Var(VIX_T), and a quadrature error
estimate. The horizon defaults to 30 days, `vix_term_30d`.

`cir_expected_sqrt(model, t, alpha, beta, ...)` computes the general
E[√(αv_t + β)]. It uses

  E√Z = π^{−1/2} ∫₀^∞ (1 − L(u²)) / u² du,

where L is the closed-form CIR Laplace transform:

  L(s) = e^{−sβ} (1 + 2cαs)^{−2κθ/σ²} exp(−sαm/(1 + 2cαs)),

with m = v₀e^{−κt} and c = σ²(1 − e^{−κt})/(4κ). The substitution
u = t/((1 − t)√E Z) maps the integral to (0, 1), and tanh-sinh quadrature
evaluates it to about 1e−13.

- No Bessel functions are needed.
- A Feller-violating d = 4κθ/σ² < 1, where the density is singular at zero,
  needs no special handling.
- The κ → 0, σ = 0 and T = 0 limits are handled exactly.

## Verification

`test/test_vix_futures.f90` checks:

- The lognormal synthetic case. The price is within 0.002 of the exact value,
  and the parity forward is exact. A parity forward that falls between strikes
  is handled by the (F − K*)² term. An inconsistent forward variance is
  flagged.
- Heston against four SciPy references, to 1e−9 relative. The actual
  agreement is about 1e−14. One case has d = 0.22.
- E[√v_T] against an independent Poisson-mixture series of chi-square half
  moments, to 1e−12.
- The σ = 0 and T = 0 closed forms.
- κ = 0, Jensen's inequality, and decay toward θ.

`tools/check_vix_futures.py` regenerates the SciPy references and compares the
CLI against them. SciPy is reference-only. The FPM build has no Python
dependency.

## VIX options

Under this Heston model the VIX smile slopes downward, and ρ has no effect.
For fitting market VIX smiles, see [VIX_OPTIONS.md](VIX_OPTIONS.md), which
puts Heston dynamics on the VIX future itself.

## Not included

- **Sharp model-free bounds from both full SPX smiles.** These are the
  functionally generated portfolios and the dual problem in Guyon, Menegaux
  and Nutz.
- **Rough Bergomi.** Jacquier, Martini and Muguruza price VIX futures under it
  with the hybrid scheme.
- **Jump models.** With jumps, the log contract no longer equals expected
  realized variance.
- **Settlement effects.** The Special Opening Quotation and the discrete
  two-expiry VIX construction both bias the replication slightly.
