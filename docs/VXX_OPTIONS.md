# Options on VXX, consistent with VIX futures and options

VXX tracks a rolling position in the first two VIX futures. An option on
VXX is therefore an option on a path of the futures curve. VIX options fix
the distribution of each future at its own expiry, but not how the futures
move before then: the volatility of a 45-day future, or the correlation of
the first and second months. That has to come from a model of the whole
curve. The model is calibrated to VIX futures (exactly) and VIX options,
and then prices VXX options with no further inputs.

- `qf_vix_two_factor`: the curve model, VIX option pricing, calibration and
  calendar helpers.
- `qf_vxx`: the index roll schedule, simulation, and European and American
  VXX options.
- `vxx_options`: a CLI.

## The curve model

    VIX_T = c + exp(θ_i + y1_T + y2_T)     at a futures expiry T_i,
    dy1 = −κ1 y1 dt + dL1,
    dy2 = −κ2 y2 dt + λ dL1 + dL2,         y1_0 = y2_0 = 0.

- **The drivers** L1 and L2 are independent Lévy processes with mean 0 and
  variances σ1², σ2² a year. Each is NIG(α, β) as in [VIX_NIG.md](VIX_NIG.md),
  or Brownian when α ≤ 0.
- **Two factors.** A fast factor and a slow one make the first and second
  months imperfectly correlated. VXX volatility depends on that
  correlation, and one factor would overstate it. λ correlates the two
  factors.
- **The floor c** comes from [VIX_DISPLACED.md](VIX_DISPLACED.md). NIG
  shocks give the upper wing of the VIX smile
  ([VIX_NIG.md](VIX_NIG.md)).
- **Clock.** The model runs on business days, with weekends counted as
  three calendar days. Every expiry is a grid day. A step's shocks enter
  with the decay to its midpoint. So each future,

      F_i(t_k) = c + exp(θ_i + e^(−κ1(T_i − t_k)) y1 + e^(−κ2(T_i − t_k)) y2 + K_i(1; k)),

  is exactly a martingale on the grid. Here K_i(u; k) is the cumulant of the
  remaining shocks.
- **Fit to today's curve.** θ_i = ln(F_i(0) − c) − K_i(1; 0) reprices
  today's futures exactly.
- **VIX options** at T_i are priced by COS on the factors' cumulant, with
  calls by parity on the future.
- **Calibration.** `vix2_calibrate` runs Levenberg–Marquardt on the VIX
  options' Black implied volatilities, with each parameter mapped
  logistically within its bounds. A parameter is held fixed by setting its
  lower and upper bounds equal.

## The index and the ETN

The S&P 500 VIX Short-Term Futures Index holds the first and second monthly
futures in contract proportions (w, 1 − w).

- **Roll period:** from the business day before one monthly expiry (B_a)
  to the business day before the next (B_{a+1}).
- **Weight:** at the close of day d, w = dr/dt, where dt is the number of
  business days in (B_a, B_{a+1}] and dr the number in (d, B_{a+1}]. A
  contract is never held on its expiry.
- **Daily return:**

      ER_{d+1}/ER_d = (w F1_{d+1} + (1 − w) F2_{d+1}) / (w F1_d + (1 − w) F2_d).

- **VXX:** VXX_d = VXX_0 · ER_d · exp((r − q) t_d). The total-return index
  adds T-bill interest r. q is the investor fee (0.89% a year) plus the cost
  of borrowing VXX, which is the yield implied by put–call parity in the VXX
  option market.
- **Forward.** Under the pricing measure the futures are martingales, so
  ER is a martingale and the VXX forward is VXX_0 e^((r − q)T). VXX's
  steady decline in contango is a real-world risk premium. It reaches
  option prices only through today's futures curve, which is fitted
  exactly.

## Pricing VXX options

`vxx_simulate` produces the factor paths on the grid:

- NIG increments are drawn as normal mixtures with inverse-Gaussian
  variances (Michael–Schucany–Haas).
- The futures on each day come from the closed form, and VXX from the index
  recursion.
- `vxx_standard_schedule` builds the weights from the listed expiries and
  the holiday list.

Options:

- **European** (`vxx_european`): uses ER_T, whose mean is 1, as a control
  variate.
- **American** (`vxx_american`): VXX options are American and physically
  settled. Longstaff–Schwartz with exercise at each close. The
  continuation value is regressed on (1, S/K, (S/K)², y1, y2) over
  in-the-money training paths, then applied to independent pricing paths.
  This estimate is low-biased, so it is floored at the European value.
- **Early exercise** matters for puts when rates are high, and for calls
  when the borrow cost q is high.

`vxx_black_vol` converts prices to Black–Scholes volatilities with yield q.

## CLI

```
fpm run --profile release vxx_options -- market.txt [paths]
```

The input file has one item per line; see the header of
`app/vxx_options.f90`:

- `valuation`, `rate`, `vxx S`, `carry q`;
- `holiday` lines;
- `future expiry price` for the monthly futures;
- `vix C|P expiry K price` for VIX options;
- `vxx C|P expiry K [price]` for VXX options;
- `start`, `lower` and `upper` (10 values each) for the model.

With VIX options and free bounds the CLI calibrates first. It then prints:

- the model;
- VIX option market and model volatilities;
- for each VXX option, the American and European prices with standard
  errors, the market price, and the model and market Black–Scholes
  volatilities.

The futures must cover the VXX options: the index holds the next two
contracts, so add futures two months beyond the last VXX expiry.

`fixtures/vxx_example.txt` is an illustrative run on an invented curve and
model, with no market prices (20,000 paths, about 10 seconds):

| expiry | kind | strike | American | European | model vol |
|---|---|---|---|---|---|
| 2027-01-15 | P | 26 | 1.009 | 1.008 | 0.81 |
| 2027-01-15 | P | 30 | 2.862 | 2.862 | 0.86 |
| 2027-01-15 | C | 30 | 2.940 | 2.936 | 0.86 |
| 2027-01-15 | C | 45 | 0.383 | 0.383 | 1.02 |
| 2027-03-19 | P | 30 | 5.341 | 5.302 | 0.92 |
| 2027-03-19 | C | 55 | 1.307 | 1.307 | 1.04 |

VXX inherits the upward skew of the VIX smile, damped by averaging over
the path.

## Verification

`test/test_vxx.f90` runs in about 15 seconds:

- **Calendar.** Standard expiries match Cboe's, including March 2025,
  which moved to Tuesday the 18th because the third Friday of April was
  Good Friday.
- **Futures.** They are repriced exactly at time 0. With NIG drivers and
  40,000 paths, simulated futures, the excess-return index (0.9968 ± 0.0022)
  and the VXX forward are martingales within sampling error.
- **VIX options.**
  - One Gaussian factor matches shifted Black to 7e-15.
  - Two NIG factors priced by COS match Monte Carlo of the factors within
    1 standard error.
- **Schedule.** Weights stay in [0, 1], equal 1 at each roll start, fall
  within a period, and never hold a contract on its expiry.
- **Single-contract limit.** A VXX that holds one future is an option on
  that future. Monte Carlo calls at 24, 30 and 38 are within 0.5 standard
  errors of shifted Black.
- **American exercise.**
  - With r = q = 0 there is no early-exercise value, and the American price
    is never below the European.
  - At r = 0.25 a deep put is worth 11.08 against 10.61 European.
  - At a borrow cost of 0.4 a deep call is exercised at once: 10.00
    against 8.65.
- **Calibration.** From the model's own VIX option prices at three
  expiries, κ1, σ1, σ2, α1 and β1 are recovered to 4 digits, with a
  volatility RMSE of 6e-15.

## Next steps, with market data

- **Calibrate to VIX options and price VXX options.** Compare the model
  and market VXX volatilities. A systematic gap points to the curve's
  dynamics: the speed of the fast factor and the factor correlation λ.
- **Joint fit.** Add VXX options to the calibration to pin down those
  dynamics. The VXX prices are Monte Carlo, so use common random numbers.
- **Borrow cost.** Estimate q for each expiry from VXX put–call parity
  rather than assuming it.
