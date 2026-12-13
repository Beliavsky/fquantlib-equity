# Bjerksund–Stensland: direct QuantLib port

The port targets the price calculation in QuantLib 1.41's
[BjerksundStenslandApproximationEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/bjerksundstenslandengine.cpp).
It retains the put-call transformation, the closed-form exercise
trigger, the reflected normal-tail terms, and the checks against
European value and immediate exercise. It omits the C++ API and
analytic Greeks. The upstream notices and terms are in
`licenses/quantlib-bjerksund.txt`.

The Fortran version normalizes by strike in its call coordinates and
combines the power and tiny normal tail in log space to avoid
intermediate overflow. Put triggers are mapped back to original
spot units. The trigger is the formula's heuristic, not an exact
optimal exercise boundary. For very small positive variance or
when the trigger formula is unusable, it returns an explicit status
and no price. It does not silently switch to BAW or to finite
differences. At expiry or exactly zero volatility it uses the
existing exact deterministic routine, separate from the port.
Negative risk-free rates remain outside this entry point's scope.

## Port fidelity versus model error

The fixture uses exactly the same 272 synthetic contracts as the
[BAW port](BAW_QUANTLIB_PORT.md), including 32 probes chosen around
the **BAW** exercise boundary. The maximum absolute difference
between this Fortran implementation and QuantLib 1.41
Bjerksund–Stensland was **1.72e-11**.

A separate comparison against concentrated finite differences gives
the following errors, in price units at strike 100. The 272-contract
groups use a 1024 × 1536 grid. The 32 boundary probes use a
2048 × 3072 grid. Approximation errors are not bounds.

| Group | Cases | BAW RMSE | Bjerksund RMSE | BAW maximum | Bjerksund maximum |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 272 | 0.03730 | 0.03803 | 0.21877 | 0.12074 |
| Calls | 136 | 0.03148 | 0.03074 | 0.16601 | 0.11955 |
| Puts | 136 | 0.04232 | 0.04414 | 0.21877 | 0.12074 |
| Near BAW exercise boundary | 32 | 0.01397 | 0.02037 | 0.04480 | 0.06446 |

The FD reference moved by no more than 8.2e-5 on the boundary
subgroup when the grid was doubled in both dimensions. On BAW's
largest-error case (a two-year put with spot 70, rate 4%, continuous
yield 9%, and vol 30%), the refined FD errors were **0.21839 BAW**
versus **0.05976 Bjerksund**. On Bjerksund's largest-error case from
the main grid (a two-year put with spot 90, rate 2.5%, no yield and
vol 30%), refined errors were **0.02721 BAW** versus **0.12165
Bjerksund**. These checks establish where each approximation helped,
not which should be the default.

One native Linux release timing across the same contracts measured
about **0.44 μs BAW** and **0.37 μs Bjerksund** per price using CPU time
with I/O outside the loop. Treat that small absolute difference as
machine- and workload-specific. Neither engine replaces finite
differences when accuracy or richer dividend inputs are needed.

## Reproduce

```sh
fpm run american_bjerksund --profile release -- fixtures/example_american_baw.csv
fpm test test_bjerksund --profile release
fpm run american_approx_benchmark --profile release
```

Normal tests use the committed reference prices. To regenerate them,
use Python with the pinned QuantLib 1.41 release:

```sh
python tools/generate_bjerksund_fixture.py \
  fixtures/baw_quantlib_141.csv fixtures/american_approx_quantlib_141.csv
```
