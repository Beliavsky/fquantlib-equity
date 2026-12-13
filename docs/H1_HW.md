# European Heston–Hull–White with positive stock–rate correlation

**Targeted QuantLib port:** the covariance correction from the QuantLib 1.41
[AnalyticH1HWEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/analytich1hwengine.cpp).
It approximates the full three-factor model. The shared-strike implementation
and stable integral at coincident decay rates and zero rate mean reversion are
**qf-equity extensions**. See [license and attribution](../licenses/quantlib-h1-hw.txt).

Use `h1_hw_price` (pure elemental) and `h1_hw_price_strip` (pure) from
`qf_heston`. They take the same arguments as the
[independent-rate engine](HESTON_HULL_WHITE.md), with `rho_sr` after the
Hull–White parameter object. The admissible correlations satisfy
`rho_sr >= 0` and `rho_sr**2 + model%rho**2 <= 1` (to roundoff).
Variance–rate correlation is zero. Negative stock–rate correlation is
deliberately unsupported: a negative additive variance can amplify large
Fourier frequencies rather than damp them. This is European pricing with
continuous dividend yield, not early exercise, fixed cash dividends, or calibration.

The engine uses QuantLib's two fits for expected square-root equity variance.
It integrates the fitted curve against the Hull–White bond loading once per
expiry, then incorporates the resulting covariance in the Fourier integrand.
The covariance integral is not a new approximation to the fitted curve.
Invalid model inputs return `qf_invalid`. A singular, non-decaying, or
otherwise unevaluable fit returns `qf_no_convergence` instead of silently
switching models. This includes stochastic fits with zero long-run variance,
variance mean reversion below 1e-12, a vanishing initial fit coefficient,
or a low-degree CIR mixture whose noncentrality exceeds the series budget.
Zero stock–rate correlation and zero rate volatility bypass the fit. The
deterministic-equity-variance branch instead integrates the actual deterministic
instantaneous volatility; for constant volatility this reduces to correlated
Black–Scholes/Hull–White.

```sh
fpm run --profile release h1_hw_demo
fpm test --profile release test_h1_hw
```

The 240 QuantLib comparisons span two variance regimes, both rights, two
positive correlations, two rate mean reversions, five strikes and three
maturities. Independent conditional Gaussian convolution checks exercise the
coincident-rate and zero rate mean reversion limits. The tests also verify
put–call parity and the Heston, independent-Hull–White and constant-volatility limits.

## Accuracy of the approximation

The H1 comparison above checks the port. It does **not** check the approximation's
accuracy against the full correlated model. The separate
[three-factor finite-difference benchmark](../benchmarks/h1_hw_fd_quantlib_141.csv)
uses the ten-year at-the-money call in QuantLib's published test setup:
spot and strike 100, rate 2%, no dividend yield, `v0 = theta = 0.05`, variance
mean reversion 0.3, stock–variance correlation −0.3, rate mean reversion 0.01,
rate volatility 0.01. The lift compares `rho_sr=0.60` with `rho_sr=0` for the
same engine and grid.

| Vol of vol | H1-HW lift | FD lift, 100×160×59×25 | FD lift, 145×215×76×33 | H1-HW lift minus finest FD |
| ---: | ---: | ---: | ---: | ---: |
| 0.30 | 2.114988 | 2.103907 | 2.104683 | +0.010305 |
| 0.60 | 2.074212 | 1.353689 | 1.357199 | +0.717013 |

The grid columns are time, log-stock, variance, and short rate. The last two
grids should be read as a refinement check, not error bounds for other contracts.
`tools/generate_h1_hw_fixture.py` regenerates the H1 price fixture.
Run it with `--fd` to regenerate the benchmark CSV on standard output.
