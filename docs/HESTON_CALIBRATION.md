# Shared Heston strips and multi-expiry calibration

Both features are **qf-equity extensions** to the [Gatheral pricing port](HESTON.md).
The optimizer is not a translation of QuantLib's calibration engine.

## Price one expiry across many strikes

`qf_heston:heston_price_strip(side, spot, strike, maturity, rate, dividend_yield,
model, out, evaluations, fallbacks [, tolerance])` is a pure subroutine.
The input arrays `side` and `strike` and output array `out` have the same
length. Spots, maturities, rates, yields and model parameters are shared.
At each integration node it evaluates both complex factors once. Only
the strike-dependent Fourier phase and pricing weights vary across the
strip. Termination uses an envelope conservative for every strike. If the
shared quadrature cannot resolve a valid row, the scalar engine retries
that row with its own grid. Invalid rows do not contaminate valid rows.

The `integer(int64)` output `evaluations` counts shared and fallback
characteristic-function evaluations; `fallbacks` counts rows sent to the
scalar engine. `out(i)%evaluations` is zero for shared integration (do
not sum it to estimate strip cost) and populated for scalar fallbacks.
The price tolerance and units are as in the scalar API. The scalar
entry point is unchanged.

```sh
fpm run --profile release --target heston_strip_benchmark
```

On a Linux release build, 64 mixed calls and puts at each of 7 days,
6 months and 2 years had maximum absolute price differences below
`4e-14` versus the scalar routine and used roughly 28–39 times fewer
characteristic-function evaluations. The measured time speedup varied
with expiry. The benchmark prints both metrics and the count of fallbacks.
This is one synthetic strip setup, not a speed guarantee for all inputs.

## Fit across expiries

`qf_heston_calibration:fit_heston_prices(slices,start,lower,upper
[,max_iterations])` is a pure function. Pass one
`heston_price_slice` per expiry, with `spot,maturity,rate,dividend_yield`,
allocated `side(:),strike(:),price(:)`, and optionally `weight(:)`.
The model uses the same five parameters at every expiry; rates and yields
may differ across slices. All option premiums and strikes use the same
units as the spot for that slice.

It minimizes the sum of squared residuals
`((model_price - observed_price)/spot) * (weight/max_weight)`.
A missing weight array means unit weights on that expiry. Weights are
positive residual multipliers; to use inverse variance in the objective,
supply inverse standard deviation. This is a price-error objective, not
an implied-volatility or relative-premium objective. There is no Feller
constraint. Bounds are caller supplied and each fitted start must be
inside them. Repeated fits with different starts are explicit.

The result includes the model, normalized weighted RMSE, status,
iterations, bound flag, local numerical Jacobian rank, and pricing work
counts. It uses box-constrained damped Gauss–Newton updates and finite
differences; a small residual or stationary point does not establish
a global minimum. `qf_ok` denotes fit convergence with full numerical
rank, `qf_ill_conditioned` denotes convergence with a rank-deficient
Jacobian in bound-scaled parameters, and `qf_no_convergence` denotes an
unresolved numerical fit. This local rank diagnostic is not a confidence
interval. Check the status and compare starts, parameter differences and
held-out prices. Quotes outside individual no-arbitrage bounds and
malformed arrays return `qf_invalid`. The API does not repair quotes.

```sh
fpm run --profile release --target heston_calibrate -- fixtures/heston_calibration_synthetic.txt
```

The input begins with counts of training expiries, held-out expiries and
starting points. The next records supply lower bounds, upper bounds and
the starts, in `v0 kappa theta sigma rho` order. For every expiry give
`n spot maturity rate dividend_yield`, followed by `n` rows of
`side strike price weight`. Training expiries come first. The held-out
prices are scored only after fitting; holdout scores use absolute price
units and are omitted (NaN) when no complete score is available.
Calls use 1; puts use -1.

### Verification

- A QuantLib 1.41 AngledContour/exp-sinh synthetic panel contains 35
  training prices across five expiries and 21 held-out prices across three
  other expiries and different strikes. All three starts recovered the
  generating parameters; worst held-out absolute price error was below
  `2e-9`. The fixture is reproducible using
  `tools/generate_heston_calibration.py`.
- `tools/check_heston_calibration.py` tests the clean panel and a second,
  noisy weighted panel against SciPy least squares using independent
  QuantLib prices. Python, SciPy and QuantLib are optional test tools.
- At zero vol of vol, two distinct models fit the same prices at 0.25 and
  1 year, yet their Black volatilities differ by 0.732 points at year two.
  The native test confirms this non-identification case, flags rank loss,
  and checks additional prices against an independent Riccati ODE Fourier
  calculation.

The calibration does not yet infer dividend yields or forwards, compare
with eSSVI on market quotes, or fit American options.

For workloads that recalibrate repeatedly, the strip and fitter expose
an optional logical `fast_quadrature=.true.`. The strip compares two
scaled Gauss–Laguerre rules and falls back to its adaptive rule when
they disagree or fail price bounds. The reported error remains a
diagnostic, not a bound. The ordinary API defaults stay adaptive. In
the [paired SPXW replay](SPXW_HESTON_ESSVI.md), this option is used only
for optimizer evaluations, and the selected fit and held-out prices
are checked with the adaptive rule.
