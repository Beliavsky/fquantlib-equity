# VIX futures

`qf_vix_futures` prices a VIX futures contract in two ways:

- **Model-free**, from the SPX forward variance and a strip of VIX options.
  This also gives the classical upper bound.
- **Under Heston**, as E[VIX_T] by one-dimensional quadrature.

```sh
fpm run --profile release vix_futures < fixtures/vix_futures_replication.txt
fpm run --profile release vix_futures < fixtures/vix_futures_heston.txt
fpm run --profile release vix_futures < fixtures/vix_options_heston.txt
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
- VIX calls against SciPy references to 1e−9 relative. The actual agreement
  is about 1e−15, including a one-week expiry.
- Put-call parity between calls, directly integrated puts and the
  Laplace-method futures price, to 1e−12, with d = 0.22.
- A call at strike → 0 equals the futures price.
- The smile slopes downward, ρ has no effect, and σ = 0 gives the intrinsic
  value.

`tools/check_vix_futures.py` regenerates the SciPy references for futures and
calls, and compares the CLI against them. SciPy is reference-only. The FPM build has no Python
dependency.

## Term structure

[VIX_TERM_STRUCTURE.md](VIX_TERM_STRUCTURE.md) applies the replication across
all listed contracts, with the VIX expiry calendar and minute-based times.

## VIX options under Heston

`heston_vix_option(side, model, strike, maturity, rate [, horizon])` returns
the present value of a European VIX option, with VIX_T = 100√(a v_T + b) as
above. It also returns the futures price E[VIX_T] for the same expiry. One
parameter set therefore prices SPX options (`heston_price`), the VIX futures
term structure and VIX options. ρ does not enter VIX prices.

`cir_option_sqrt` computes E[(±(√(αv_t + β) − k))⁺]. It writes v_t = cX,
where X is noncentral chi-square with d = 4κθ/σ² degrees of freedom and
noncentrality v₀e^{−κt}/c. The density is the Poisson mixture of chi-square
(d + 2j) densities, so no Bessel functions are needed. At each node the
series starts from its largest term, in log space, and runs outward by the
term ratio μx/(2(j+1)(d/2+j)). That costs one exponential and two log-gamma
calls per node, however many terms the series needs.
The density is public as `noncentral_chi2_density(x, half_d, mu)`, which is
pure and elemental. With half_d = 0 it gives the continuous part only, without
the atom at zero. The 3/2 VIX pricer ([THREE_HALVES.md](THREE_HALVES.md)) uses
it too.

- Calls integrate over (x*, ∞) and puts over (0, x*), where
  x* = max(0, (k² − β)/α)/c. Both use tanh-sinh quadrature.
- When d < 2 the density behaves like x^{d/2−1} near zero. For ranges that
  start at 0, the substitution x = y^{2/d} removes this singularity exactly.
  Without it, the d = 0.22 test case failed to converge.
- κθ = 0 adds an atom at zero.
- The tanh-sinh levels are nested: each level halves the step and evaluates
  only the new nodes. `heston_vix_future` uses the same nesting.

`heston_vix_option_strip(side, model, strike, maturity, rate, out [, horizon])`
prices one expiry's strikes, with sides mixed, and computes the futures price
once. An invalid row (a bad side or strike) gets `qf_invalid` and leaves the
other rows alone. Its prices are identical to `heston_vix_option`'s.

At -O2, an option costs about 0.12 ms in a strip and 0.2 ms alone, down from
about 1 ms before the series recurrence and the nesting. A futures price costs
0.06–0.11 ms.

**The smile slopes down.** With v0 = θ = 0.04, κ = 1.5, σ = 0.5 and
T = 0.25 (`fixtures/vix_options_heston.txt`), the futures price is 17.73.
The Black-76 implied volatility falls from 1.21 at strike 12 to 1.09 at the
money and 0.69 at strike 50. Market VIX smiles rise with strike. This is the
documented failure of one-factor Heston to fit SPX and VIX jointly. For fitting
market VIX smiles, see [VIX_OPTIONS.md](VIX_OPTIONS.md), which puts Heston
dynamics on the VIX future itself.

[VIX_JOINT.md](VIX_JOINT.md) fits these Heston prices to SPX and VIX markets
together, and measures how far the smile slopes the wrong way.

The 3/2 model in [THREE_HALVES.md](THREE_HALVES.md) produces an upward VIX
smile while still pricing SPX options. The 4/2 model in [FOUR_TWO.md](FOUR_TWO.md) adds a Heston
term to it.

Not to be confused with `vix_option_heston` in `qf_vix_options`, which models
the future, not SPX variance.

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
