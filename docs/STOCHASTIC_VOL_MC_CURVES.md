# Dated curves in Heston and Bates Monte Carlo

This is a **qf-equity extension**, not a new QuantLib port.
The Heston and Bates European and Bermudan Monte Carlo pricers take the
same `forward_path` inputs as the [finite-difference pricers](STOCHASTIC_VOL_CURVES.md).
Build them from dated discount curves with `discount_forward_path`
(Actual/365 Fixed, log-linear discount factors). Supply
`rate_path=` and/or `yield_path=` to replace either flat input
independently; give a finite placeholder for the corresponding flat
argument. Rates on supplied paths must lie in [-0.5, 0.5], and the
last endpoint must be the option maturity.

```fortran
call discount_forward_path(rate_curve, expiry, rates, status)
if (status /= qf_ok) error stop 'Rate curve does not cover expiry'
out = bates_bermudan_mc(side, spot, strike, maturity, 0._dp, yield, model, jumps, &
                         exercise, dividends=dividends, rate_path=rates)
```

Deterministic carry integrates r minus q and discounting integrates r
over calendar time. The European no-cash engine only needs the terminal
integrals. The Bermudan engine integrates through each exercise or
cash date and discounts rollback between actual exercise dates. Curve
knots do not add simulation events: integrating the drift across a
knot gives the same spot distribution at the next event, and leaves
diffusion and jump sampling unchanged. For a put whose stock is
absorbed at zero, the best remaining exercise date maximizes the
discounted strike, which can be an intermediate date for mixed-sign
rates. Flat paths preserve the original flat-rate code path.

## CLI

```sh
fpm run --profile release --target bates_bermudan -- P 100 100 2024-12-30 0 0 .035 1.4 .05 .50 -.65 .85 -.11 .20 .23 .50 .74 --valuation-date=2024-01-01 --curve=fixtures/sv_rate_path.csv --dividend-curve=fixtures/sv_yield_path.csv --cash=.50:5
```

The same date and curve flags are accepted by `heston_mc_vanilla`,
`bates_mc_vanilla`, `heston_bermudan`, and `bates_bermudan`.
With `--valuation-date=YYYY-MM-DD`, replace maturity in years with an
ISO expiry date. Cash and early exercise events remain calendar-year
fractions from valuation. Curve CSV files use `date,discount`; the
dividend file's discount factor is `exp(-integral(q dt))`. Curve-factor
extrapolation is off unless enabled separately with `--extrapolate`
or `--dividend-extrapolate`. Without date and curve flags, pass the
original numeric maturity and flat inputs.

## Verification

`test_sv_mc_curves` checks exactly unchanged explicit flat paths,
a dated Black limit, equal expiry integrals for European prices,
and an absorbed put whose optimal exercise moves from 0.25 to 0.50
under a curve with the same expiry discount factor. Its value rises
from 99.00498 to 103.04545 in this deliberately exaggerated timing
test. The suite also compares stochastic Heston and Bates Bermudan
cases with a cash dividend and exercise at a curve knot against
their finite-difference counterparts.


The two Monte Carlo/grid gaps were 0.03479 and 0.03409 per share,
both below one Monte Carlo standard error. The CLI checks cover all
four executables, compare numeric and ISO-date flat inputs byte for
byte, and reject missing dates, duplicate files, and extrapolation
without a matching curve.
