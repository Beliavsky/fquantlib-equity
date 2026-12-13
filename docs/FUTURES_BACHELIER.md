# European Bachelier futures-option strips

This qf-equity extension wraps the library's existing normal pricing kernel
using the same dated contract record as the Black–76 strip. It supports
negative, zero, and positive futures prices and strikes; no displacement is
added. There is no automatic model switch or interpretation of a Black
volatility as a normal volatility.

```sh
fpm run --profile release futures_bachelier < fixtures/futures_bachelier.txt
```

Use `qf_futures_bachelier::bachelier_futures_option(market, side, strike, volatility)`
for a single option or elemental array evaluation. The pure
`bachelier_futures_strip(market, side, strike, volatility, out)` accepts
aligned arrays, including mixed sides and per-strike volatility. Call
and put are side 1 and -1, respectively. The result includes price,
delta and gamma with respect to the futures quote, and vega per **one
absolute unit of annual normal volatility**. The input volatility is in
futures-price units per square root year, not percent. The normal model
uses the existing kernel's numerical domain, including option tenors
up to 100 years. Multiply by any contract multiplier separately.

Dates and margining follow [the Black–76 interface](FUTURES_BLACK76.md),
with a common `futures_option_market` type. Tenor is Actual/365 Fixed to
option expiry, not futures maturity. Style 1 is upfront premium PV with
the expiry discount; style 2 is an idealized daily-margined quote,
without upfront discounting, under deterministic rates. There is no
clearing ledger, exchange rounding, or settlement calendar. A same-day
valuation takes the supplied quote as fixing and returns undiscounted
intrinsic (status 7). A past expiry reports status 7 and no price; no
historical fixing is inferred. Invalid inputs return status 1. With
zero total standard deviation, ATM delta/gamma are NaN and vega is the
right derivative in volatility. No early exercise is modeled.

CLI: give the case count and then, for each case,
`valuation_date option_expiry futures_maturity futures_price expiry_discount margining nlegs`,
followed by `nlegs` rows of `side strike normal_volatility`.
Dates are `YYYY-MM-DD`. A positive finite expiry discount in the
common input range is required even where it is not used.

## Validation

`python tools/check_futures_bachelier.py EXECUTABLE OUTPUT.json` uses
QuantLib 1.44's [Bachelier formula](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/blackformula.cpp)
for prices and closed-form derivatives for the Greeks. A positive-integrand
SciPy quadrature independently checks prices, including cases up to 35
standard deviations out of the money. QuantLib and SciPy are optional
reference dependencies, not native build dependencies. See
`benchmarks/futures_bachelier.json`.

For a synthetic call with (F=-20), (K=-15), total normal standard
deviation 5 and discount 0.99, the upfront premium is **0.41241158**
and the idealized daily-margined quote is **0.41657735**. Raising both
futures and strike by 20 leaves prices and Greeks unchanged. The
refactored Black–76 demo gives byte-identical output to 0.192.0.
