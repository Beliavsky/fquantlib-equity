# Path-dependent volatility (Guyon–Lekeufack)

`qf_pdv` implements the four-factor Markovian path-dependent volatility model
of Guyon and Lekeufack ("Volatility is (mostly) path-dependent", Quantitative
Finance, 2023). Volatility is a function of the index's own past:

    dS/S = (r − q) dt + σ_t dW,
    σ_t = clip(β0 + β1 R1_t + β2 √R2_t, σ_min, σ_max),
    R1 = (1 − θ1) R1,0 + θ1 R1,1,   dR1,j = λ1,j (σ dW − R1,j dt),
    R2 = (1 − θ2) R2,0 + θ2 R2,1,   dR2,j = λ2,j (σ² − R2,j) dt.

- **R1** is an exponentially weighted average of past returns. With β1 < 0 a
  fall raises volatility: the leverage effect.
- **R2** is a weighted average of past squared returns: volatility
  clustering.
- Each is a mix of a fast and a slow exponential kernel, a Markovian stand-in
  for the paper's power-law kernels.
- **One Brownian motion.** The model is complete, so it needs no market price
  of volatility risk.
- **State:** (R1,0, R1,1, R2,0, R2,1). `pdv_with_history(model, returns, dt)`
  rolls it forward through past returns, oldest first.
- **Clip:** the affine form can go negative after a large rally, so σ is
  clipped to [σ_min, σ_max]. These are components with defaults 0.02 and 3.
- **Parameters:** β0, β1, β2, λ1,0, λ1,1, θ1, λ2,0, λ2,1, θ2, plus the state.

## Discretization

Each step dt holds σ fixed over the step:

- **Return:** σ√dt z.
- **ln S:** a log-Euler step, so S/F is an exact martingale.
- **R1,j** ← e^{−λ dt} R1,j + (1 − e^{−λ dt})/dt · return.
- **R2,j** ← e^{−λ dt} R2,j + (1 − e^{−λ dt}) σ².

## SPX options

SPX options are priced by plain Monte Carlo with antithetic pairs. The
payoff is regressed on two controls with known means: the forward, and the
martingale ∫σ dW. The intercept is the price, and put-call parity holds to
rounding. With a single Brownian motion there is nothing to condition on, so
the noise is larger than for the conditional Monte Carlo of the quintic and
Bergomi models.

## VIX futures and options: regression Monte Carlo

VIX_T² = 1e4/τ E[∫_T^{T+τ} σ² dt | state at T] has no closed form:

- **Inner paths:** each outer path to T gets one antithetic pair of inner
  paths over the 30 days. Their average integral is an unbiased but noisy
  sample of the conditional expectation.
- **Regression:** least squares on all 35 monomials of degree ≤ 3 in the
  standardized state (R1,0, R1,1, √R2,0, √R2,1) turns these samples into
  VIX_T², as in Longstaff–Schwartz. A state variable that does not vary
  (T = 0, β1 = 0) is dropped.
- **Cross-fitting:** each half of the paths is priced with the coefficients
  from the other half, so a path's own inner noise does not enter its VIX.
- **Prices:** the future and options are averages over the outer paths. VIX
  call − put parity holds to rounding. E[VIX²] is the mean of the inner
  samples.
- **Random numbers:** Philox with a fixed seed, so prices are smooth in the
  parameters.

```fortran
call pdv_price_strip(side, spot, strike, T, r, q, model, out, paths=32768, steps_per_year=1000)
call pdv_vix_option_strip(side, model, strike, T, r, vout, paths=32768, steps_per_year=1000)
f = pdv_vix_future(model, T)          ! T = 0: spot VIX
model = pdv_with_history(model, daily_returns, 1.0_dp/252)
```

The base model in the tests has β0 = 0.05, β1 = −0.08, β2 = 0.65,
λ1 = (50, 8), θ1 = 0.3, λ2 = (30, 3) and θ2 = 0.4, starting from a flat state
R1 = 0, R2 = 0.03. Its VIX smile at T = 0.15 rises steeply: implied
volatility 0.567 at the money and 0.716 at 1.4F, the shape the market shows
and the two-factor Bergomi model lacks. Spot VIX is 17.11, against
100σ0 = 16.26.

To fit the model to index history and get today's state, see
[PDV_HISTORY.md](PDV_HISTORY.md).

## Joint SPX + VIX fit

`fit_pdv_spx_vix` and `pdv_spx_vix_residuals` in `qf_vix_joint`:

- **Without `state`:** eleven parameters, the nine and a flat time-0 state
  (r1, r2), read from r10 and r20 of start, lower and upper.
- **With `state`** (R1,0, R1,1, R2,0, R2,1), say from `pdv_with_history`: the
  state is held, and nine parameters are fitted.
- **Log scale:** β0, the λs and r2 move on a log scale when their lower
  bounds are positive.
- **Monte Carlo:** `paths` and `steps_per_year` set both simulations.

The CLI mode is `pdv`, with eleven values per start/lower/upper line:

```sh
fpm run --profile release --flag "-fopenmp" vix_joint_fit -- pdv < fixtures/vix_joint_skewed_pdv.txt
```

Every evaluation runs Monte Carlo for each SPX expiry and each VIX expiry, so
this is the slowest fit in the library.

**Time-0 state from history.** Optional lines after `weights` replace the
flat (r1, r2) with a full state, which is then held:

- `state R10 R11 R20 R21` gives the state directly.
- `history prices.csv column` runs the daily filter `pdv_with_history`
  (dt = 1/252) over the log returns of that column of a CSV whose first
  column is the date. The start line's kernel speeds are used, and at least
  30 prices are needed.

The state depends on the λs, so hold them too (lower = upper), say at the
values from `pdv_history_fit`. The CLI warns if they are free. The r1 and r2
columns then only fill the slots, and the report prints the state used.

## Verification

`test/test_pdv.f90` checks:

- **History.** A long run of equal returns e drives R1,j to e/dt and R2,j to
  e²/dt, to 1e−12.
- **β1 = 0.** Volatility then follows an ODE. Against an RK4 reference, the
  VIX future matches to 1e−5 relative (13.6079 vs 13.6077). SPX matches
  Black–Scholes on ∫σ² within 2 standard errors.
- **VIX against nested Monte Carlo.** This is independent code with its own
  random numbers: 8000 outer paths, each with 200 antithetic inner pairs.
  The future and four options (0.85F put; F, 1.3F, 1.6F calls) agree within
  about 1 combined standard error. The regression future is 17.052, the
  nested one 17.035 ± 0.047.
- **VIX parity** to 1e−11, and E[VIX²] ≥ F².
- **SPX against plain Monte Carlo.** Independent code, no controls, its own
  random numbers: five strikes agree within 2 combined standard errors.
  Parity holds to 1e−11, and prices are reproducible.
- **Joint recovery.** A small market has two SPX expiries of five strikes,
  two futures and two VIX expiries of four options, priced with 4096 paths
  and 250 steps a year. From about 3% off in all eleven parameters, the fit
  converges (status 0, full rank 11) in 32 iterations to rmse 7e−14,
  recovering every parameter.
