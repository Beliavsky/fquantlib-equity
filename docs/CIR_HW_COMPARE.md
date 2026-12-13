# Same-curve CIR and Hull–White European equity options

This is a **qf-equity extension**, not a new QuantLib translation. It
uses the existing [CIR equity solver](CIR_EQUITY.md) and
[analytic Hull–White equity solver](BSM_HULL_WHITE.md). The two models
share spot, equity volatility, continuous dividend yield, short-rate
mean reversion, equity–rate Brownian correlation and the initial rate
discount curve. The Hull–White discount is the **exact unshifted CIR
discount** at each requested maturity, not a constant rate approximation
or a curve interpolated between a few maturity knots.

Two Hull–White rate volatilities answer different questions:

1. **Forward variance match:** identify the variance of the CIR rate
   integral under the option's expiry-forward measure, and match it to
   the Hull–White rate-integral variance. At zero correlation this also
   matches the terminal log-equity variance. It does not match the rest
   of the distribution, and at nonzero correlation it need not match
   the total equity variance.
2. **Initial diffusion match:** use `eta_HW = eta_CIR * sqrt(r0)`.
   This matches the short-rate shock size at the initial state, not the
   rate-integral variance. The Hull–White diffusion is constant while
   the CIR diffusion changes with the rate.

The variance match is an experiment **at each expiry**. It is not a
single Hull–White calibration and should not be used as one across
exercise dates. Neither comparison fits the CIR model to a supplied
market curve. Scope is European vanilla options with constant equity
volatility and no fixed cash flows.

## Run and use it

```sh
fpm run --profile release cir_hw_compare < fixtures/cir_hw_compare.txt
fpm test --profile release test_cir_hw_compare
python tools/check_cir_hw_compare.py PATH_TO_CIR_HW_COMPARE
```

The CLI header is `S T q equity_vol r0 kappa theta eta rho NX NR NT domain_scale count`.
Each option supplies `side strike/forward`: side 1 is call, −1 is put.
Output includes both matches, the common discount and forward, each
price and separate pricing statuses. `match_cir_hw(t, parameters)`
prepares the expiry; `compare_cir_hw_price` is pure elemental and
accepts scalar or conformable strike/side arrays. For now the CIR
grid solves strikes independently.

## Method and validation

For `I = integral_0^T r(s) ds` and
`L(lambda) = E[exp(-lambda*I)]`, discounting to the expiry-forward
measure exponentially tilts the distribution by `exp(-I)/L(1)).
Hence the required rate variance is the second derivative of
`log L(lambda)` at 1. The Fortran matcher integrates the first and
second sensitivities of the affine CIR Riccati equation, scaling out
small rate volatility rather than subtracting nearly equal bond
values. The Python verifier differentiates the closed transform at
55 decimal digits instead. At zero correlation the CIR price
reference inverts the independent equity/CIR transform twice with
different damping. The Hull–White references independently integrate
the rate kernel and apply Black with the shared discount.

For signed correlations the test also checks the Hull–White analytic
variance. The CSV marks the signed CIR values as **unbenchmarked** for
this seven-year case; the zero-correlation CIR transform cannot
validate them. Wider grids and separate signed-correlation CIR
benchmarks are appropriate before using those differences.

In the synthetic seven-year case, the common discount is 0.8099663
and the common forward is $111.1558. The forward-measure CIR integral
variance is 0.02929533; the Hull–White rate vol is 2.80337% on the
variance match versus 3.16228% on the diffusion match.

| Strike / forward | Option | CIR | HW, variance match | HW, diffusion match |
| ---: | :--- | ---: | ---: | ---: |
| 0.70 | Put | 7.6969 | 7.6708 | 7.8290 |
| 1.00 | Call | 21.6081 | 21.4619 | 21.6863 |
| 1.60 | Call | 8.7708 | 8.4531 | 8.6639 |

The table uses the independent CIR Fourier prices. At the ATM strike
the sign of the comparison reverses depending on what is matched.
Even refitting HW rate vol to the CIR ATM price (3.04153%) would
leave about $0.1805 at the 1.60-forward strike. In the two-year panel,
the ATM variance-matched difference by independent Fourier is only
about $0.00206 per share. These are synthetic examples, not a general
ordering of CIR and Hull–White option prices.

The underlying approaches are documented in [QuantLib's CIR bond
implementation](https://github.com/lballabio/QuantLib/blob/v1.41/ql/models/shortrate/onefactormodels/coxingersollross.cpp)
and [Black–Scholes/Hull–White engine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/analyticbsmhullwhiteengine.cpp).

See the [comparison checks](cir_hw_compare_checks.csv) for the individual
strikes, both Hull–White prices, and the grid refinement changes.

An [independent signed-correlation CIR benchmark](CIR_SIGNED_CORRELATION.md)
was added in 0.140.0. It checks the signed values separately from the
original zero-correlation Fourier benchmark.
