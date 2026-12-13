# Bjerksund–Stensland European futures spread engine

A **targeted QuantLib 1.44 port** of [BjerksundStenslandSpreadEngine][ql].
This is a European spread-option method, not the similarly named
American single-asset approximation. Kirk and Schwartz–Smith calls keep
their existing defaults and interfaces.

The two models take the same dated market inputs and price European options
on the first future minus the second future. Both assume positive jointly
lognormal futures. Bjerksund–Stensland values the actual payoff on an
approximate exercise region, rather than replacing the payoff with a Black
option as Kirk does. Its unadjusted output is a lower bound in exact
arithmetic under this model: exercising in states where the true payoff
is negative (or not exercising in states where it is positive) can only
lose value versus optimal exercise at expiry.

## API and CLI

Use `qf_futures_spread`:

- Pure elemental `bjerksund_stensland_futures_spread(market, vol1, vol2, correlation, side, strike)`.
- Pure `bjerksund_stensland_futures_spread_strip(market, vol1, vol2, correlation, side, strike, out)`.

The returned type is `bjerksund_spread_result`. Its `price` is floored at
discounted intrinsic (at least as good as exercise everywhere or nowhere at
expiry), `raw_price` is the unfloored QuantLib-style value, and
`used_intrinsic_floor` records whether the price was increased. The other
fields are `effective_stddev` (of the exercise proxy, not an implied vol) and
`status`. A floored zero is **not** a reliable estimate of a tail option.

The domain, premium/daily-margin convention, and date/status conventions are
as for [Kirk](FUTURES_SPREAD.md). The stochastic approximation needs positive
`F2+K`; it allows a signed spread strike. At zero strike it uses the exact
exchange formula with a stable variance calculation. If the exercise proxy
loses all variance at a nonzero strike, the port returns intrinsic rather than
dividing by zero; the true spread may still have time value.

```sh
fpm run --profile release futures_spread_compare < fixtures/futures_spread_compare.txt
fpm run --profile release futures_spread_speed
```

The compare program takes the same input as the Kirk program and shows both
prices, both statuses, and the Bjerksund raw value and floor flag. The speed
program measures the native strip APIs without input or per-price output.

## Validation

The raw port matched the actual QuantLib engine within 2.9e-14 across 872
synthetic prices. The primary 864-row panel has maturities from 30 to 365
days, correlations from -0.75 to 0.9999, and multiple vol pairs and strikes.
Against independent conditional quadrature, mean absolute error fell from
0.01042 (Kirk) to 0.000754 (Bjerksund–Stensland), and maximum absolute error
from 0.17472 to 0.01596 per unit. Kirk was still closer by more than
1e-8 on 82 prices, versus 560 for Bjerksund–Stensland.

For the nearly locked one-year call with futures 78 and 75, vols 40% and 30%,
correlation 0.9999, discount 0.97 and strike 25, Kirk returned 0.52542,
Bjerksund–Stensland 0.37446, and quadrature 0.37928. The floor was not used in
that case. In a more extreme signed-strike test the raw put was negative, so
the port returned zero and set the floor flag; the independent put was
positive but only about 0.00000319 per unit.

In three Linux optimized timings of 1.815 million prices per engine the median
times were roughly 0.12 seconds (Kirk) and 0.11 seconds (Bjerksund–Stensland).
That is comparable throughput on this panel, not a general speed ranking.

```sh
python tools/check_bjerksund_spread.py /path/to/futures_spread_compare \
  --speed-executable /path/to/futures_spread_speed --json benchmarks/bjerksund_spread.json
```

The optional checker requires SciPy and QuantLib 1.44. The Fortran build does not.
See [attribution and license](../licenses/quantlib-bjerksund-spread.txt).

[ql]: https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/basket/bjerksundstenslandspreadengine.cpp
