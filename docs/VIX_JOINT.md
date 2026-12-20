# Joint SPX + VIX calibration: Heston, 3/2, 4/2, SVVJ, SVCJ, Schöbel–Zhu, quintic OU, two-factor Bergomi and PDV

`qf_vix_joint` fits one Heston parameter set to SPX options, VIX futures and
VIX options at the same time. It is a **diagnostic**: it shows how much a
one-factor model has to give up in one market to fit the others. Heston cannot
produce the upward-sloping VIX smile seen in the market (see
[VIX_FUTURES.md](VIX_FUTURES.md)). On market data the VIX-option residuals stay
large, and how large they stay is the benchmark a richer model has to beat.

```sh
fpm run --profile release vix_joint_fit < fixtures/vix_joint_skewed.txt
```

Before fitting, [VIX_CONSISTENCY.md](VIX_CONSISTENCY.md) checks model-free whether
the three markets agree. On the skewed example they do not: the VIX options
imply 55% of the SPX-implied VIX variance at T = 0.05. That limits every fit
below.

## Interface

`fit_heston_spx_vix(spx, futures_maturity, futures_price, vix, start, lower,
upper, weights [, max_iterations])` takes:

- `spx(:)`: `heston_price_slice` from `qf_heston_calibration`, one expiry of
  option premiums each.
- `futures_maturity(:)` and `futures_price(:)`: quoted VIX futures.
- `vix(:)`: `vix_option_slice`, holding maturity, rate, the quoted future,
  sides, strikes and premiums.

Residuals come in three blocks:

| block | residual | pricer |
|---|---|---|
| SPX options | (model − market) / spot, times any per-row slice weight | `heston_cos_price_strip`, falling back to `heston_price_strip` |
| VIX futures | (model − quote) / quote | `heston_vix_future` |
| VIX options | (model − market) / quoted future of that expiry | `heston_vix_option_strip` |

`weights = [spx, futures, options]` multiplies each block. A zero weight leaves
a market out of the fit, but it is still reported. The result holds:

- the fitted model;
- the weighted RMSE;
- the unweighted RMSE of each block (`spx_rmse`, `futures_rmse`,
  `options_rmse`);
- the status, iterations, Jacobian rank and `at_bound`.

`heston_spx_vix_residuals` evaluates all three blocks for any parameter set.

The optimizer is the bounded Levenberg–Marquardt scheme used by
`qf_heston_calibration`. Parameters are mapped to the unit box. Coordinates at
an outward bound are frozen. The Jacobian uses central differences with step
1e−5 on the unit box.

**Validity edges.** When a difference point leaves the valid set, or fails
to price, that coordinate uses a one-sided difference from the centre. Before
this fallback, one such point ended the fit.

**Parallel Jacobian (opt-in).** The Jacobian's ten residual evaluations (14 for 4/2) are
independent, and every pricer is `pure`. Built with OpenMP, they run in
parallel:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- three_halves < fixtures/vix_joint_skewed_three_halves.txt
```

Results are bit-identical to the serial build. `OMP_NUM_THREADS` sets the
thread count. Without `-fopenmp` the directive is a comment. Because of the
directive, the two fit functions are no longer `pure`. The residual functions
still are.

`-fopenmp` builds the whole project into a separate fpm build directory, and
the first build takes as long as a full build. Only the joint fit uses it;
`test_vix_joint` and `test_three_halves` pass in that build. The rest of the
suite hasn't been run with it.

SPX COS pricing uses tolerance 1e−9, as in `qf_heston_calibration`.

**Stopping.** The fit converges when one of these holds:

- the projected gradient is below 1e−7 of its scale;
- no step lowers the objective, and either the RMSE is below 1e−9 (the
  pricers' noise level) or a step damped by λ ≥ 1e10 still prices but doesn't
  help;
- five accepted steps together lower the cost by less than 1e−5 of itself.

The pricers' noise (about 1e−9 of spot, divided by a difference step of 1e−5)
puts a floor under the gradient that the first test can't get past on real
fits. The 4/2 fit used to spend 20 iterations moving the RMSE in its fifth
digit and then stop with status 6. A rejected trial that fails to price is
never taken as evidence of a minimum.

**Zero weights.** A block with weight 0 is not priced while fitting, so the
SPX-only fit doesn't price VIX at all. The final report prices every block,
and a pricing failure in a zero-weight block only makes its RMSE NaN. Before
this change, a VIX option that failed to converge rejected every trial of the
4/2 SPX-only fit.

The CLI runs two fits on the same data: SPX alone (weights 1, 0, 0) and the
weights you supply. It prints both parameter sets and block errors, then every
instrument's quote with both fitted values. For VIX options it also prints
Black-76 implied volatilities: the quote's on the quoted future, and each
model's on its own futures price.

## Example: an upward VIX smile Heston cannot fit

The fixture is a synthetic market:

- **SPX** options at T = 0.1, 0.25 and 0.5, nine strikes each, and **VIX
  futures** at 0.05, 0.13 and 0.21. Both come from Heston with v0 = 0.05,
  κ = 2.5, θ = 0.045, σ = 0.7 and ρ = −0.7.
- **VIX options** at 0.05 and 0.13 are instead Black-76 on the Heston future,
  with volatility 0.9 + 0.8·ln(K/F). That smile rises with strike, as in the
  market.

| fit | v0 | κ | θ | σ | ρ | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|---|---|---|
| SPX only | 0.0500 | 2.50 | 0.0450 | 0.700 | −0.700 | 1e−11 | 4e−10 | 0.042 |
| joint | 0.0518 | 4.71 | 0.0384 | 0.592 | −0.867 | 7.1e−4 | 5.2e−3 | 0.019 |

Fitting SPX alone recovers the generating model to about 1e−8, and the VIX futures
match too. The VIX options are off by 4.2% of the futures price. The joint fit
halves that error but distorts SPX (7.1e−4 of spot) and the futures (0.5%). It
still cannot match the VIX smile's *shape*. At T = 0.05 the implied
volatilities are:

| K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|
| quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| SPX-only Heston | 1.53 | 1.43 | 1.35 | 1.28 | 1.19 |
| joint Heston | 1.13 | 1.07 | 1.01 | 0.96 | 0.91 |

The joint fit gets the level right near the money, but the slope still has the
wrong sign. Changing parameters cannot fix that, because ρ does not affect VIX
prices under Heston.

## The 3/2 model

`fit_three_halves_spx_vix` takes the same market inputs and runs the same
optimizer, with `three_halves_parameters` for start and bounds. It returns a
`three_halves_joint_fit_result` holding the same fields as the Heston result.
`three_halves_spx_vix_residuals` evaluates the three blocks. The pricers are:

- **SPX:** `three_halves_price_strip`, tolerance 1e−9.
- **Futures:** `three_halves_vix_future`.
- **VIX options:** `three_halves_vix_option_strip`.

Parameter sets that break the martingale condition κ − ρε + ε²/2 > 0 are
rejected as invalid (see [THREE_HALVES.md](THREE_HALVES.md)).

Two things differ from the Heston fit:

- **Log scale.** v0, κ, θ and ε move on a log scale in the unit box, whenever
  their lower bounds are positive. ρ stays linear.
- **Shared futures.** A VIX future whose maturity equals a quoted VIX option
  expiry takes its price from that expiry's option strip. The strip computes
  the future from the same VIX table anyway, so the value is identical and
  costs nothing extra.

```sh
fpm run --profile release vix_joint_fit -- three_halves < fixtures/vix_joint_skewed_three_halves.txt
```

The fixture holds the same market as above. Only the start and bounds differ:
start (0.05, 20, 0.05, 5, −0.8), lower (0.001, 0.1, 0.001, 0.5, −0.99), upper
(1, 200, 10, 30, 0.5).

| model, fit | v0 | κ | θ | ε or σ | ρ | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|---|---|---|---|---|
| Heston, joint | 0.0518 | 4.71 | 0.0384 | 0.592 | −0.867 | 7.1e−4 | 5.2e−3 | 0.0193 |
| 3/2, SPX only | 0.0462 | 0.162 | 10.0* | 10.2 | −0.99* | 3.3e−4 | 0.083 | 0.0260 |
| 3/2, joint | 0.0443 | 0.100* | 7.21 | 10.0 | −0.769 | 1.8e−3 | 8.2e−3 | 0.0089 |

\* at a bound.

The joint 3/2 fit halves Heston's VIX-option error, and at the short expiry
its smile slopes the right way. Implied volatilities:

| T | K / F | 0.85 | 1.00 | 1.15 | 1.30 | 1.50 |
|---|---|---|---|---|---|---|
| 0.05 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.05 | joint 3/2 | 0.93 | 1.00 | 1.06 | 1.11 | 1.17 |
| 0.05 | joint Heston | 1.13 | 1.07 | 1.01 | 0.96 | 0.91 |
| 0.13 | quote | 0.77 | 0.90 | 1.01 | 1.11 | 1.22 |
| 0.13 | joint 3/2 | 0.83 | 0.89 | 0.93 | 0.97 | 1.01 |

The 3/2 smile is still too flat: about half the quoted slope at T = 0.05, and
less at T = 0.13. The price is SPX accuracy: 1.8e−3 of spot, against 7.1e−4
for Heston.

**This comparison favours Heston on SPX.** The SPX quotes and futures were
generated by Heston, so 3/2 can't fit them exactly. Even fitting SPX alone, it
leaves 3.3e−4 of spot, and it misses the futures by 8%. On market data neither
model is the generator.

**Only κθ is identified.** The drift is κv(θ − v) = κθ·v − κ·v². These quotes
fix κθ, the mean-reversion speed at low variance: 1.62 in the SPX-only fit and
0.72 in the joint fit. They don't support the quadratic term. Each fit pushes κ
down, or θ up, until one of them reaches its bound.

In linear coordinates that valley is a hyperbola, κ = const/θ. With θ ≤ 10
the SPX-only fit was still crawling along it after 40 iterations, with the RMSE
changing in the fifth digit. On a log scale the valley is a straight line, and
the same fit converges in 22 iterations; the joint fit takes 11. On market data,
treat κ and θ as one number, κθ, unless long-dated quotes pin down the
quadratic term.

**Speed.** One 3/2 residual evaluation over this fixture takes about 0.12 s,
against about 0.02 s for Heston. Sharing two of the three futures saves about
20 ms of that. The CLI's two fits, 34 iterations in all, take about
3.5 minutes serially and 82 s with OpenMP on 8 cores. Those times were measured
while other jobs were loading the machine.

## The 4/2 model

`fit_four_two_spx_vix` fits the seven 4/2 parameters (v0, κ, θ, σ, ρ, a, b) with
the same optimizer. `four_two_spx_vix_residuals` evaluates the three blocks.
The pricers are:

- **SPX:** `four_two_price_strip`, tolerance 1e−9.
- **Futures:** `four_two_vix_future`, shared with option strips as for 3/2.
- **VIX options:** `four_two_vix_option_strip`.

All parameters except ρ move on a log scale when their lower bounds are
positive.

**The σ face.** With b > 0 the model needs 2κθ > σ² (Feller) and
2(κθ + ρσb) > σ² (martingale), and the second is stricter when ρ < 0. σ's unit
coordinate spans [σ_lo, min(σ_hi, cap)], where
cap = min(√(2κθ), ρb + √(ρ²b² + 2κθ)), less a relative 1e−9. So that boundary
is a face of the box that projected steps can follow, not a cliff of rejected
trials. At the face, `at_bound` is set.

**Multi-start.** `more_starts(:)` adds starting points. Invalid ones are
skipped, the lowest weighted RMSE wins, and `start_index` reports which start
that was. `four_two_from_three_halves(model, b [, a])` in `qf_four_two` turns
a 3/2 fit into a 3/2-basin start. The CLI accepts several `start` lines in
four_two mode, and its summary rows end with the winning start.

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- four_two < fixtures/vix_joint_skewed_four_two.txt
```

Parameter lines take seven values. On the skewed market:

| model, joint fit | SPX rmse | futures rmse | VIX-option rmse |
|---|---|---|---|
| Heston | 7.1e−4 | 5.2e−3 | 0.0193 |
| 3/2 | 1.8e−3 | 8.2e−3 | 0.0089 |
| 4/2, Heston-basin start | 8.6e−4 | 6.6e−3 | 0.0186 |
| 4/2, 3/2-basin start | 2.0e−3 | 9.2e−3 | 0.0066 |
| SVVJ | 1.4e−3 | 2.2e−3 | 0.0050 |
| SVCJ, staged | 9.5e−4 | 1.5e−3 | 0.0043 |
| Schöbel–Zhu | 7.2e−4 | 6.9e−3 | 0.0199 |

The two 4/2 starts end in different models. One is Heston with a vanishing
3/2 term; the other is 3/2 with a small Heston term (a = 0.029). Neither keeps
Heston's SPX fit and 3/2's VIX smile together. One ρ gives the two terms
opposite leverage, and the generating Heston model breaks Feller, which the
4/2 model with b > 0 can't. See [FOUR_TWO.md](FOUR_TWO.md).

## Heston with jumps in the variance (SVVJ)

`fit_svvj_spx_vix` fits (v0, κ, θ, σ, ρ, λ, η), Heston plus exponential jumps in
v at rate λ with mean η (see [SVVJ.md](SVVJ.md)). `svvj_spx_vix_residuals`
evaluates the three blocks. The pricers are `svvj_price_strip`,
`svvj_vix_future` and `svvj_vix_option_strip`. All parameters except ρ move on
a log scale. The model is valid on the whole box, so there is no Feller face.

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- svvj < fixtures/vix_joint_skewed_svvj.txt
```

It gives the lowest VIX errors in the table above, futures and options both,
and its smile slopes up at both expiries. The cost is SPX: 1.4e−3 of spot,
with ρ at −0.99. Both CLI fits take 14 s with OpenMP.

`fit_svcj_spx_vix` adds correlated price jumps (μ_J, ρ_J, δ_J), ten parameters
(CLI mode `svcj`, fixture `vix_joint_skewed_svcj.txt`). Fitted directly from a
generic start, it stalls in a worse minimum. `fit_svcj_staged` fits Heston,
then SVVJ, then SVCJ, each from the one before, with several price-jump starts
in the last stage. From the same generic start, it improves all three blocks
over SVVJ, and ρ comes off its bound. The CLI's svcj mode uses it. See
[SVVJ.md](SVVJ.md).

## Schöbel–Zhu

`fit_sz_spx_vix` fits (σ0, κ, θ, ν, ρ), with volatility itself an
Ornstein–Uhlenbeck process (CLI mode `schobel_zhu`, fixture
`vix_joint_skewed_sz.txt`). VIX prices are exact Gaussian integrals. Its VIX
smile slopes down, as Heston's does, and on the skewed market it fits no
better than Heston. See [SCHOBEL_ZHU.md](SCHOBEL_ZHU.md); its recovery test is
in `test/test_vix_models.f90`.

## Quintic OU

`fit_quintic_spx_vix` fits the quintic OU model (ρ, H, ε, a0, a3, a5, ξ0, ξ∞,
k_ξ; a1 = 1), in CLI mode `quintic` with fixture
`vix_joint_skewed_quintic.txt`. VIX prices are Gaussian integrals. SPX prices
come from conditional Monte Carlo with fixed random numbers, so the fit is much
slower than the closed-form models. Optional `paths` and `steps_per_year` set
the Monte Carlo. See [QUINTIC_OU.md](QUINTIC_OU.md); the recovery test is in
`test/test_quintic_ou.f90`.

## Two-factor Bergomi

`fit_bergomi2f_spx_vix` fits the two-factor Bergomi model (ν, θ, k1, k2, ρ12,
ρs1, ρs2, ξ0, ξ∞, k_ξ), in CLI mode `bergomi2f` with fixture
`vix_joint_skewed_bergomi2f.txt`. VIX prices are two-dimensional Gaussian
integrals and SPX prices come from conditional Monte Carlo. Its VIX smile is
nearly flat. See [BERGOMI2F.md](BERGOMI2F.md); the recovery test is in
`test/test_bergomi2f.f90`.

## Path-dependent volatility (PDV)

`fit_pdv_spx_vix` fits the Guyon–Lekeufack model, in CLI mode `pdv` with
fixture `vix_joint_skewed_pdv.txt`.

- **Without `state`:** eleven parameters, β0, β1, β2, λ1,0, λ1,1, θ1, λ2,0,
  λ2,1, θ2 and a flat time-0 state (r1, r2).
- **With `state`:** the state (R1,0, R1,1, R2,0, R2,1) is held fixed, say from
  `pdv_with_history` on past returns, and nine parameters are fitted.
  In the CLI, a `state` or `history prices.csv column` line after `weights`
  sets it (see [PDV.md](PDV.md)).
- **Pricing:** both SPX and VIX are Monte Carlo, VIX by regression on the
  state, so each evaluation is the slowest of any model here.

See [PDV.md](PDV.md); the recovery test is in `test/test_pdv.f90`.

## Double-mean-reverting model (DMR)

`fit_dmr_spx_vix` fits Gatheral's DMR model (v0, v′0, κ1, κ2, θ, η1, η2, α,
β, ρ1, ρ2, ρ12), in CLI mode `dmr` with fixture `vix_joint_skewed_dmr.txt`.
A parameter whose lower and upper bounds are equal is held fixed. VIX² is
linear in (v_T, v′_T), so VIX futures and options come from a Monte Carlo of
the two variances to expiry. SPX prices come from conditional Monte Carlo.
See [DMR.md](DMR.md); the recovery test is in `test/test_dmr.f90`.

## Cont–Kokholm

`fit_ck_spx_vix` fits the Cont–Kokholm model (ξ0, ξ∞, k_ξ, σ_z, k, λ_j, η_j,
ρ, λ_s, μ_s, δ_s), in CLI mode `ck` with fixture `vix_joint_skewed_ck.txt`.
Parameters with equal bounds are held. VIX futures and options are closed
form (COS). SPX prices come from Monte Carlo over the variance driver, with a
Poisson series of Black–Scholes prices per path. See
[CONT_KOKHOLM.md](CONT_KOKHOLM.md); the recovery test is in
`test/test_cont_kokholm.f90`.

## Verification

`test/test_vix_joint.f90` checks:

- **Consistent market.** Residuals vanish at the true parameters. From the
  start (0.03, 1.5, 0.06, 0.4, −0.4), the joint fit recovers all five to
  1e−4 relative, with full Jacobian rank. It takes 6 iterations.
- **Skewed market.** The SPX-only fit matches SPX and futures. The joint fit
  lowers the VIX-option error but raises the SPX error, and the VIX-option
  error stays above 1e−3.
- **Input checks.** All-zero weights and mismatched futures arrays are
  rejected.
- **3/2 recovery.** A small 3/2 market has two SPX expiries of five strikes,
  two futures and four VIX options. Residuals vanish at the true parameters
  (0.05, 15, 0.06, 6, −0.8). From (0.045, 13, 0.055, 5.4, −0.72), the joint
  fit recovers all five to 1e−8 relative in 6 iterations, with full rank. The
  test's bound is 1e−4.

- **4/2 fit.** A small 4/2 market has the same layout, with truth (0.04, 3,
  0.05, 0.4, −0.6, 0.9, 0.005). Residuals vanish there. From 2% off, the fit
  reaches rmse 6e−15 in 8 iterations, at rank 6 of 7, so the test checks the
  fit, not the parameters. A start that breaks Feller with b > 0 is rejected.
  With `more_starts` holding an invalid start and a valid one, the invalid one
  is skipped and the fit still reaches rmse < 1e−6.
- **SVVJ fit.** The same layout from (0.04, 3, 0.03, 0.5, −0.7, 2, 0.05).
  Residuals vanish there. From about 10% off, the fit reaches rmse < 1e−6 and
  recovers the long-run variance θ + λη/κ to 1e−3. A start with λ < 0 is
  rejected.

The test's three Heston fits take about 1.5 s at -O2, with 10 residual evaluations
per iteration for the central-difference Jacobian. They took about 14 s before
the faster VIX option pricing and the COS term-cap fix (see
[HESTON_COS.md](HESTON_COS.md)).

The 3/2 recovery takes 6 iterations and 88 residual evaluations. That is about
12 s serially on an idle machine, and 5–11 s with OpenMP while the machine was
loaded. From a start 40% off, it takes 23 iterations.
