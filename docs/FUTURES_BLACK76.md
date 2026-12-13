# European Black–76 futures-option strips

This qf-equity extension uses the existing native Black kernel. It does not
port a new pricing formula. Its public interface takes an observed futures
price and two separate contract dates. [QuantLib's Black formula](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/blackformula.hpp)
and [Black process](https://github.com/lballabio/QuantLib/blob/v1.44/ql/processes/blackscholesprocess.hpp)
are the numerical references.

```sh
fpm run --profile release futures_black76 < fixtures/futures_black76.txt
```

The module `qf_futures_black76` exports a `futures_option_market` record:
valuation day, option expiry day, underlying futures maturity day, margining
style, observed futures price, and discount factor to **option expiry**.
The integer days are Gregorian ordinals from `qf_dates::iso_day`. Volatility
is annualized (decimal), with Actual/365 Fixed from valuation to option
expiry. No carry is applied to the supplied futures price. Futures maturity
validates contract ordering and does not enter the Black formula.

- Style **1**, `futures_premium_style`: present value in underlying price
  units. Use the supplied discount, including values above one when
  appropriate.
- Style **2**, `futures_daily_margin`: idealized undiscounted
  futures-style settlement quote under deterministic rates. This is **not**
  an upfront premium PV. A valid positive expiry discount must still be
  supplied; its value does not enter the result for style 2.
  See [CME's margining guide](https://www.cmegroup.com/education/articles-and-reports/a-primer-on-margining-styles-for-options)
  for the difference in cash flows. The library does not implement exchange
  variation-margin ledgers, settlement rounding, or stochastic funding.

`black76_futures_option(market, side, strike, volatility)` is elemental.
`black76_futures_strip(market, side, strike, volatility, out)` takes arrays
of the same length and returns results in their original order. Side is
`1` for calls and `-1` for puts. Price and Greeks are per underlying unit;
multiply by the contract multiplier separately. Delta and gamma are with
respect to the futures quote. Vega is per 1.0 change in annualized
volatility (divide by 100 for a one-vol-point change). Strike, expiry
discount, and implied volatility are held fixed for delta and gamma.

The CLI takes a case count, then one header per case:
`valuation_date option_expiry futures_maturity futures_price expiry_discount margining nlegs`,
followed by `nlegs` rows of `side strike volatility`. Dates are
`YYYY-MM-DD`. Standard Black–76 requires positive futures and strike.
Invalid inputs yield status 1 and NaNs. Option expiry cannot follow
futures maturity. On the expiry day the input futures quote is assumed to
be the expiry fixing and the result is intrinsic, with status 7; a past
expiry is also status 7, but no historical fixing is inferred and price
is NaN. At the zero-variance ATM kink, delta and gamma are undefined;
vega is the right volatility derivative. No other exercises are supported.

## Reproducing the benchmark

Run `python tools/check_futures_black76.py EXECUTABLE OUTPUT.json` using
QuantLib 1.44's Python bindings. QuantLib is not a native build dependency.
The 3,888 BlackCalculator checks cover both settlement factors and
compare prices and all three Greeks; 18 separate premium-style checks
route through QuantLib's analytic engine with a BlackProcess.

For a futures quote of 100, an ATM call at 24% volatility and 5% funding,
the 91-day option is worth 4.71870 as an upfront premium, or quotes
4.77789 under idealized daily margining. Using the 170-day futures maturity
as the option expiry instead gives 6.37676. The fixture is synthetic, not
a current exchange quote.
