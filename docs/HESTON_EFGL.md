# Exponentially fitted Heston quadrature

An opt-in, native Fortran adaptation of
[QuantLib v1.44 ExponentialFittingHestonEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/exponentialfittinghestonengine.cpp).
It prices European calls and puts under ordinary Heston with flat carry.
Defaults for pricing and calibration, and the Bates and stochastic-rate engines,
are unchanged.

```text
fpm run --profile release heston_cos_strip -- efgl < fixtures/heston_cos_strip.txt
```

The Fortran interfaces in `qf_heston` are the pure elemental `heston_efgl_price`
and pure `heston_efgl_price_strip`. The latter takes a common spot, maturity,
rate, dividend yield and parameter vector, with side and strike arrays. It reports
total characteristic-function evaluations and the number of rows routed away from
the fitted rule. Expiry and deterministic variance dispatch directly to the
usual exact limits and are not included in that count.

## Calculation and limits

The 147 upstream 64-node quadratures are indexed by scaled absolute log-forward
moneyness. The weights already remove the exponential weight. Away from the
forward, we select the closest stored frequency and rescale the nodes so that
the oscillation at the fitted nodes is exactly the stored frequency. Near the
forward the zero-frequency rule is reused. Adjacent calls and puts of the same
strike share the integrated time value. Pricing the out-of-the-money side and
adding intrinsic value avoids subtracting intrinsic value from a near-equal
call price. The exact table generator, source SHA256 and attribution are provided.

This adaptation uses a fixed real contour and either a matched Black control
variate or, within its supported domain, the same asymptotic control as the
native tail engine. It does not reproduce QuantLib's optional angled contours or
all of its constructor options. If a second, differently scaled rule disagrees
at the requested tolerance, or if the time value is unresolved or the frequency
is outside the table, the row goes to the existing tail/Fourier path. The
inter-rule discrepancy is a numerical diagnostic, not a rigorous error bound.
This check matters: on the slow-decay 130 call, QuantLib's default fitted engine
differed from the adaptive reference by approximately 0.00000414 per share;
the native fitted check rejected that case and used the tail method instead.

## Measured on Linux

Median CPU milliseconds per complete price request, with 1e-9 normalized
tolerance. All native fitted prices in this comparison include any fallback.

| Test | Fitted | COS | Fourier | Tail |
|---|---:|---:|---:|---:|
| Ordinary one-year strip, 122 contracts | 1.37 | 0.14 | 0.23 | 2.16 |
| One-week strip, 54 contracts | 0.28 | 0.05 | 0.19 | 0.15 |
| Steep two-year strip, 162 contracts | 2.52 | 55.34 | 51.45 | 5.70 |
| 91-day 68-strike put at spot 100 | 0.038 | 15.47 | 14.26 | 1.98 |

On the steep strip the fitted rule accepted all 162 contracts, with maximum
price error below 8e-11 per share versus QuantLib 1.44 adaptive integration.
The 91-day wing is an example of a single quote that exercises the adaptive
fallback on the baseline, not a general speed ratio. The one-day wide strip
fell back on 12 of 22 rows; slow-decay tests fell back on every row. These
findings favor enabling the rule selectively, not replacing the ordinary COS
or tail paths.

`tools/check_heston_efgl.py EXE --stress --output results.json` compares 401
scenario prices, another 192 prices from a seeded parameter sweep, and three
independent SciPy quadratures on the slow-decay model. The saved comparison is
`benchmarks/heston_efgl.json`; failed sibling solvers are reported separately
instead of being assigned zero prices. Native regression tests also verify
parity, shared nodes, fallback, input validation and the exact Black limit.
