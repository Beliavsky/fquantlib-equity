# European options on a two-futures spread

This is a targeted port of [QuantLib 1.44's KirkEngine][kirk], not a new
stochastic model. It values European puts and calls on
`F1(T) - F2(T) - K` with jointly lognormal futures, constant annual volatilities
and constant log-return correlation. A calendar-spread option on two crude-oil
futures is one possible application. The quotes used here are synthetic.

## Fortran API

`qf_futures_spread` exports the pure elemental function
`kirk_futures_spread(market, vol1, vol2, correlation, side, strike)` and the pure
batch subroutine
`kirk_futures_spread_strip(market, vol1, vol2, correlation, side, strike, out)`.
The strip shares date and market preparation; it preserves caller ordering and
allows both sides at each strike. Each result has `price`, `effective_stddev`
(the Kirk total standard deviation, not an implied vol), and a `qf_equity` status.

`futures_spread_market` fields, in constructor order:

1. Valuation day, option expiry day, first futures maturity day, second futures
   maturity day (ordinal integers, e.g. from `qf_dates::iso_day`).
2. Settlement convention: `futures_premium_style` (1) or
   `futures_daily_margin` (2).
3. First futures price, second futures price, and expiry discount factor.

Volatilities refer to the **option** horizon (Actual/365 Fixed), never to the
futures maturity dates. Neither future may mature before the option expires.
Use already-quoted futures prices; do not apply equity carry separately. The
upfront premium uses the supplied expiry discount factor. Daily margining uses
a unit factor and is an idealized settlement quote, not a clearing ledger.
Both legs and the strike must use common payoff price units; contract lot size
and hedge ratios are not modeled.

A spread strike can be negative, but a stochastic Kirk leg requires positive
futures and `F2 + K > 0`. The implementation rejects values outside its
numerical domain (including a Black total standard deviation above 32).
Use a normal model for signed futures. At expiry the engine returns intrinsic
from the supplied expiry quotes; past expiry returns NaN rather than assuming
today's quotes are the missing fixing. Both return `qf_expired`. Invalid input
returns `qf_invalid` and NaN; invalid strikes do not invalidate other strip rows.

## Run

```sh
fpm run --profile release futures_spread < fixtures/futures_spread.txt
```

Input starts with the case count. Each case header has valuation, option expiry,
and two futures maturities (four ISO dates), followed by the two futures prices,
discount factor, margining, the two volatilities, correlation and leg count.
Each leg is a line of `side strike`, with +1 call and -1 put.

## Approximation checks

The approximation treats the volatility contribution of the second future as
`w * vol2`, with `w = F2/(F2+K)`. We evaluate Black on `F1` versus `F2+K`
and compute the width without subtracting nearly equal variances. At zero strike
this is the exact exchange-option value under the model, but at nonzero strikes
the approximation is not exact and no strip arbitrage guarantee is made.

The reproducible checker compares 870 synthetic prices with the actual
QuantLib 1.44 Kirk engine and with independently conditioned Gaussian
quadrature. It integrates the out-of-the-money side and applies parity for
the in-the-money side. Conditioning on either future gives the same reference
to within 9e-15 in this panel. Expiries span 30, 182 and 365 days. The strike and
correlation stresses are sensitivity examples, not market calibration.

| Synthetic 1-year call, futures 78 and 75, discount 0.97 | Kirk | Quadrature |
|---|---:|---:|
| K = 3, vols 36% and 32%, rho = 0.85 | 5.715803 | 5.716385 |
| K = 0, vols 40% and 30%, rho = 0.9999 | 4.641900 | 4.641900 |
| K = 25, vols 40% and 30%, rho = 0.9999 | 0.525423 | 0.379281 |

Kirk matches QuantLib to within 9.3e-14; the biggest gap against quadrature
anywhere in this synthetic panel is 0.174717 per unit. Nearly perfect
correlation is not a blanket guarantee of accuracy: in the third row the
absolute gap is 0.146142 and Kirk is about 39% high. The quadrature is a
reproducibility tool, not an automatic fallback in the Fortran API.

```sh
# Python checker requires QuantLib 1.44 and SciPy; the Fortran package does not.
python tools/check_futures_spread.py /path/to/futures_spread --json benchmarks/futures_spread.json
```

See [attribution and license](../licenses/quantlib-kirk.txt).

[kirk]: https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/basket/kirkengine.cpp
