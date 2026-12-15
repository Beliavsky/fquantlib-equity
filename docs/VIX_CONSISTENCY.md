# Model-free SPX / VIX consistency and VVIX

`qf_vix_consistency` checks whether the SPX options, a VIX future and the VIX
options on the same expiry agree with each other, before any model is fitted.
It also computes VVIX. When the markets disagree, no model can fit all three,
and the check shows by how much.

```sh
fpm run --profile release vix_consistency < fixtures/vix_consistency_heston.txt
fpm run --profile release vix_consistency < fixtures/vix_consistency_skewed.txt
```

[VIX_BOUNDS.md](VIX_BOUNDS.md) goes further: it bounds the future from both SPX
smiles, and measures how far the VIX smile must move to be consistent with
them. Add a `bounds` line to the input to get both.

## The checks

Let fv be the SPX forward variance over [T, T + 30 days], so that
E[VIX_T²] = 10⁴ fv, and let F be the quoted VIX future.

- **Jensen bound.** F ≤ 100√fv.
- **Convexity gap.** Var(VIX_T) can be computed in two ways:
  - from SPX and the future: 10⁴ fv − F²;
  - from the VIX options (Carr and Wu): 2e^{rT}[∫₀^{K\*} P dK + ∫_{K\*}^∞ C dK] − (F − K\*)².

  The convexity gap is the first minus the second, in points². It is zero
  when the markets agree. `vix_futures_replication` solves the same identity
  for F, and the CLI reports that value as `replicated_future`.
- **Parity.** The VIX options' parity forward should equal F.
- **Static arbitrage in the VIX strip.** Calls must be nonincreasing, with
  slope ≥ −e^{−rT}, convex, and at least e^{−rT}(F − K)⁺. Puts are the mirror
  image. `vix_strip_violations` counts the failed inequalities.
- **VVIX.** The Cboe VIX formula is applied to the VIX option strip, which is
  how Cboe computes VVIX: `vvix_term` gives one expiry's variance, and
  `vvix_index` interpolates two expiries to 30 days.

## Interface

- `vix_consistency(forward_variance, maturity, rate, quoted, strike, call, put)`
  takes a call and a put at every strike, as present values in index points.
  It returns a `vix_consistency_result`:
  - `upper_bound`, `parity_forward`, `replicated`;
  - `spx_vix_variance`, `option_vix_variance`, `convexity_gap`;
  - `vvix_variance`, `vvix`;
  - `violations`, `bound_violated`, `status`.

  `status` is `qf_outside_bounds` when an implied variance is negative, which
  means the inputs are inconsistent. The values are still returned.
- `spx_forward_variance(term_years, term_variance, maturity, fv, status [, horizon])`
  computes fv from SPX term variances (`vix_term`), interpolating total
  variance linearly.
- `vix_strip_violations(maturity, rate, forward, strike, call, put)` returns
  −1 for malformed input.
- `vvix_term(maturity, rate, strike, call, put)` and
  `vvix_index(t1, variance1, t2, variance2)`.

## CLI

`vix_consistency` reads the `vix_joint_fit` input format: the `spx`,
`vix_futures` and `vix_options` sections. Later lines are ignored, except an
optional model line:

```
model heston v0 kappa theta sigma rho
model svvj   v0 kappa theta sigma rho lambda eta
model svcj   v0 kappa theta sigma rho lambda eta mu_j rho_j delta_j
```

- **SPX.** For each slice it computes the Cboe term variance. Where only one
  side is quoted at a strike, the other comes from put-call parity on spot,
  rate and dividend yield. Slices may come in any order.
- **VIX.** For each option expiry it computes all the checks above. A strike
  quoted on one side only is filled by parity on the quoted future, so the
  parity check then holds by construction. The coarse 5-strike strips in the
  `vix_joint_*` fixtures are too short for the integral; the
  `vix_consistency_*` fixtures have strikes 8–80 in steps of 1.
- **Model.** With a model line, the same report is computed for that model on
  the same strikes, with its exact E[VIX_T²] and future.
- **VVIX.** The output ends with a 30-day VVIX when two option expiries bracket
  30 days.

## Results

Both fixtures share SPX options from the Heston model v0 = 0.05, κ = 2.5,
θ = 0.045, σ = 0.7, ρ = −0.7, quoted at 181 strikes on each of four
maturities: 0.05 and 0.13, and both plus 30 days. The VIX futures in both are
Heston's.

- `vix_consistency_heston.txt` has Heston VIX options.
- `vix_consistency_skewed.txt` has the upward smile of the joint-fit examples
  (Black-76 volatility 0.9 + 0.8 ln(K/F)).

| fixture | T | spx Var(VIX) | option Var(VIX) | gap | replicated F | quoted F | VVIX term |
|---|---|---|---|---|---|---|---|
| Heston | 0.05 | 44.50 | 44.66 | −0.15 | 21.101 | 21.104 | 149.2 |
| Heston | 0.13 | 86.96 | 87.09 | −0.13 | 19.889 | 19.892 | 135.4 |
| skewed | 0.05 | 44.50 | 24.48 | **+20.0** | 21.581 | 21.104 | 93.3 |
| skewed | 0.13 | 86.96 | 92.62 | **−5.7** | 19.743 | 19.892 | 96.4 |

- **Heston fixture.** The −0.15 points² gap (0.35%) comes from discretizing
  the strip with a strike step of 1. The model row matches it to 0.01 points².
- **Skewed fixture.** The markets disagree:
  - At T = 0.05 the VIX options imply only 55% of the VIX variance the SPX
    strip and the future imply.
  - At T = 0.13 they imply 6.5% more.

  No model can match all three markets. This is why the joint fits in
  [VIX_JOINT.md](VIX_JOINT.md) always pay in at least one block.
- **VVIX.** The 30-day VVIX is 141 for the Heston fixture and 95 for the
  skewed one.

Passing the staged joint SVCJ fit as the model line
(`model svcj 0.0396 4.92 0.001 0.427 -0.53 0.81 0.19 -0.145 0.16 0.001`) gives
Var(VIX_T) = 33.1 at T = 0.05, between the SPX side's 44.5 and the options'
24.5. Its 30-day VVIX is 95.4, against the market's 95.3. The fit matches the
smile's overall level and settles between the two inconsistent variances.

## Verification

`test/test_vix_consistency.f90` checks the following:

- **Lognormal VIX_T** (F = 20, volatility 0.9, T = 0.1, strikes 0.25–250):
  - the parity forward is exact;
  - 10⁴ fv − F² equals F²(e^{s²T} − 1);
  - the gap is below 0.2% and the replicated future is within 0.002;
  - VVIX is within 0.05 of 90.

  It also checks that a too-low fv sets `bound_violated` and
  `qf_outside_bounds`, and that a negative future is rejected.
- **Heston** E[VIX²] against its own VIX option strip (strikes 8–80 in
  steps of 0.5): the gap is below 0.1% of Var(VIX_T), and there are no
  violations.
- **Arbitrage counts:**
  - a clean strip has none;
  - a bumped call gives exactly one convexity violation;
  - a put below intrinsic is caught;
  - a one-strike strip returns −1.
- **VVIX:** two expiries with flat volatility 0.8 interpolate to 80 at 30 days.
- **Forward variance:** the flat, rising, beyond-last-term and custom-horizon
  cases.
