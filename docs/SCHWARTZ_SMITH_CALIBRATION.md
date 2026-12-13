# Joint Schwartz–Smith futures option calibration

This is a **qf-equity extension**, not a QuantLib port. It fits a constant
risk-neutral mean-reversion speed, short- and long-factor volatilities, and
their correlation. Today's futures prices are inputs, not fitted quantities.
For model dynamics, see [Schwartz–Smith futures](SCHWARTZ_SMITH_FUTURES.md)
and [Schwartz and Smith (2000)](https://doi.org/10.1287/mnsc.46.7.893.12034).

`qf_schwartz_smith_fit` takes outright annualized Black vols and spread-option
premiums. The fit minimizes the sum of squared (model − target) / scale
residuals, one per observation. For example, use a bid–ask midpoint and
half-width, or explicit tolerances, in each observation's own units. This is
weighted least squares, **not** a bid–ask feasibility solve. An RMS below one
does not imply every quote lies within its band; check the maximum residual.
Use matching quote conventions and a common observation time. The model has
no strike-dependent smile; ATM outright vols are a natural starting point.

`ss_spread_price` uses the analytic Black exchange price at zero strike and
[positive conditional quadrature](FUTURES_SPREAD_QUADRATURE.md) for all other
strikes. It does not calibrate against Kirk or Bjerksund–Stensland. The existing
spread engine defaults are unchanged. The numerical quadrature envelope
continues to apply (in particular, total log widths no greater than six).
Only positive futures and live options are supported.

## Fortran API

```fortran
use qf_schwartz_smith_fit, only: ss_outright_quote, ss_spread_quote, &
    ss_fit_result, fit_schwartz_smith, ss_outright_vol, ss_spread_price

! fit = fit_schwartz_smith(outright_training, spread_training)
! predictions = ss_spread_price(fit%model, spread_holdout)
```

Each input group must be nonempty. Dates are Gregorian ordinals on Actual/365F.
The pure fit uses up to six deterministic starts in a bounded, damped
least-squares search. Bounds are [0.001, 30] per year for mean reversion,
[0.0001, 3] for each annualized volatility, and [−0.999, 0.999] for factor
correlation. Zero-volatility and rank-degenerate limits are not separately
optimized. The search is local from each start, not a global-optimality proof.
Observations accept positive finite scales of at least 1e−12, vols through
100, and premium, strike magnitude and futures levels through 1e12.

The result reports model, scaled RMS and worst scaled residual, status,
`local_rank` (0–4) and `at_bound`. Status 0 indicates solver convergence, not
market fit or identifiability. Status 6 can return the best available model
without claiming convergence; no finite iterate means NaN parameters. Local
rank is based on the scaled residual Jacobian in log-positive-parameter and
linear-correlation coordinates, using a relative threshold of 1e−6. It is a
local sensitivity diagnostic, not an uncertainty interval. Rank below four
or an active bound calls for caution. To test transfer across maturities,
hold out entire delivery pairs, not randomly scattered strikes from each pair.

## Reproduce

```text
fpm run --profile release schwartz_smith_calibrate < fixtures/schwartz_smith_calibrate.txt
```

Input starts with `today n_vol n_train n_holdout`. Then volatility rows are
`expiry delivery volatility scale`. Then training spread rows followed by
holdout rows are
`expiry delivery1 delivery2 margining F1 F2 discount side strike price scale`.
Margining 1 means premium paid upfront; 2 means idealized daily-margined
quote. Side is 1 for call, −1 for put. Prices and price scales are in futures
price units. Output prints four parameters, the fit diagnostics, and
observed price, prediction, and signed error per holdout. No holdout enters the
fit. `tools/check_schwartz_smith_calibration.py --exe PATH` reproduces independent
SciPy comparisons (not a build dependency).

## Results and limitations

- Three clean synthetic panels each use 10 outright vols and 18 spread quotes
  across two expiries. The 18 held-out premiums per panel use three delivery
  pairs absent from training. The maximum error across 54 held-out premiums
  was 1.54e−10 price units. This checks implementation, not model realism.
- Perturbing the mids in one panel gives a weighted RMS of 0.617472597, in
  agreement with a separate SciPy least-squares fit.
- A valid three-contract equicorrelated covariance can still fail the model.
  At fixed expiry, for ordered deliveries, Schwartz–Smith zero-strike exchange
  widths satisfy `w13 = w12 + w23` because the long factor cancels and the short
  loadings are ordered. Three equal, positive observed widths cannot satisfy
  that relation. The Fortran test checks that the fit reports nonzero error
  and that an underdetermined input panel is not reported as full rank.

These are synthetic prices, not evidence of predictive accuracy on quoted
commodity options. No seasonality, time-dependent parameters, or live market
calibration is included.
