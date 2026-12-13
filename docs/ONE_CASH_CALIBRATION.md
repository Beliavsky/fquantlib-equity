# Fit European option quotes around one cash dividend

This is a **qf-equity extension**, not a QuantLib port. It is a small
parametric calibration, not general dividend-aware Dupire inversion.
No market data or American quote fitting is used.

## Model and fit

The known inputs are spot, flat continuously compounded rate and
dividend yield, the first diffusion change time, cash amount and
ex-date, and the pre-drop mixture weight. Volatility is constant until
the change time. Between that time and the ex-date, a two-lognormal
common-forward mixture specifies the European marginals. Its local
variance is the density-weighted average of the component variance
rates. The first component stays at the initial volatility; the
other can rise above it. The ex-date transition is
`S_after = max(S_before - cash, 0)`. Subsequent diffusion uses one
constant volatility. The model range and yearly volatility search
bounds (3% to 120%) are checked.

`qf_cash_calibration:fit_one_cash_model` takes European point prices
and fits three volatilities by staged bounded least squares in price
units, using the quotes in each stage only for its new parameter:

1. Early quotes through the first change time fit the initial volatility.
2. Later pre-drop and ex-date quotes fit the mixture component volatility.
3. Quotes expiring after the drop fit the subsequent volatility, keeping
   the fitted pre-drop distribution fixed.

This is not a simultaneous fit or a guarantee of a global optimum on
noisy quotes. Fit output includes per-stage RMS, quote counts and flags
for parameters at a bound. A fit requires at least one quote per stage.
Price labels distinguish before and after settlement **only** at the
ex-date. Use point prices rather than bid/ask bounds in this version.

An ex-date call settling after the jump equals the pre-drop call at
strike `K+cash`. The matching put equals the pre-drop put at `K+cash`
minus the pre-drop put at strike `cash`, because of the floor. After the
event, the fitter integrates conditional Black prices over the pre-drop
mixture with the same cash transition. It integrates intrinsic value
analytically and quadratures only time value, which keeps the limit just
after the ex-date stable. It does not smooth the surface
through the jump. `reprice_one_cash_fd` evaluates the same fitted model
through the separate supplied-local-volatility PDE engine; it takes a
mixed-right strike strip at one expiry and an optional settlement flag.

## Run the verification

```sh
fpm run --profile release one_cash_calibration_demo
fpm test --profile release test_one_cash_calibration
python tools/generate_one_cash_calibration_fixture.py --fortran
```

The fixture uses a $100 spot, $10 dividend at 0.375 years, continuous
rate 8% and yield 1%, a 0.125-year change time, and a 14% wing weight.
Training and held-out quotes were generated with independent midpoint
Gaussian quadrature (including the absorbing cash floor) and Black
prices. Sixteen quotes were used for fitting. The 12 held-out prices
share no training expiry/strike pair across either right and include
same-day settlement on both sides of the drop.

The fit recovered **19%, 54%, and 27%**. The largest held-out error was
about $0.00091 per share on a 440-by-720 PDE grid and $0.00047 on a
1100-by-1600 grid. Mislabelling the two pre-drop ex-date training quotes
as post-drop raised the middle-stage RMS to about $1.41 per share.
This synthetic test is intentionally within the fitted model family;
it verifies implementation and event ordering, not market fit quality.

Calibration of a flexible market smile, treatment of bid–ask ranges,
and multiple cash dividends are outside this fitter's scope.
