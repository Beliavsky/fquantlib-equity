# Kahale European smile interpolation

**Targeted QuantLib 1.44 port:** the Black-plus-linear pieces, wing fits,
and central convex-core selection from
[`KahaleSmileSection`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/termstructures/volatility/kahalesmilesection.cpp)
and [`SmileSectionUtils`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/termstructures/volatility/smilesectionutils.cpp).
See [license and attribution](../licenses/quantlib-kahale.txt).

The pure `fit_kahale` takes a forward, sorted strikes, and **undiscounted
call premiums**. It returns the inclusive first and last retained input
indices, or a nonzero status if no fit was established. Use the optional
nonnegative displacement for shifted lognormal inputs, and
`exponential=.true.` to select the exponential right wing. This is one
European expiry at a time. The code does not enforce calendar arbitrage
constraints or accept normal volatilities as interchangeable quotes.

The native API ports the **interpolated** route. It does not pass through
an unchecked source smile between anchors and does not copy QuantLib's
optional deletion of isolated arbitrage points. It reports a contiguous
convex core, trimming or rejecting an unresolvable section; it does not
refit market quotes inside their bid/ask spreads. The existing convex
bid/ask fit remains available for that distinct task.

`kahale_price` is elemental and returns a discounted option premium,
the undiscounted unit digital call `-dC/dK`, and the shifted Black implied
volatility with a separate IV status. It answers out to the shifted
lower endpoint `K=-shift`, where IV is undefined. Use a positive expiry
for IV and do not mistake a wing fit for observed quotes.

## Differences from upstream

- We solve in shifted and normalized coordinates and use the correct
  shifted parity when inverting the OTM put. The upstream option-price
  path shifts both quantities correctly, but its IV path uses the
  unshifted strike with the shifted forward. In a compiled positive-shift
  panel, 29 nontrivial OTM puts had successful positive native IV
  roundtrips while QuantLib returned zero. The negative-forward shifted
  fixture was rejected by the direct upstream constructor; its native
  price agrees with the equivalent unshifted QuantLib fit.
- A forced wing cutoff is applied **before** fitting the adjacent pieces.
  At the forced $110 join, the observed slope jump was about 0.10724
  in QuantLib and 0.0000031 with the native centered difference using
  a $0.0001 bump. The latter is consistent with the continuous native
  slope. No slope jump or atom is intentionally inserted.
- The native left wing uses the analytic Black digital (bounded by one)
  instead of QuantLib's finite-difference sanity check. In near-intrinsic
  tails, rounding can therefore lead to different retained indices.

## Verification

The 484 compiled QuantLib price checks (flat and skewed smiles, Black
and exponential wings, positive shift) matched within $1.2e-11 per share
on the tested dollar-scale panels. Tests also check retained anchors,
decreasing bounded digitals on a dense grid, parity, and the forced-wing
and shifted-IV cases.

On synthetic sparse strips, both methods were fit only to the six
training strikes. The baseline uses the project's bid/ask convex repair
and linear price interpolation, with **no extrapolation**. The table
scores RMS premium errors on the common held-out set; it also shows
coverage outside that set rather than silently dropping it.

| Training pattern | Common held-out count | Kahale RMS | Convex linear RMS | No convex baseline price |
|---|---:|---:|---:|---:|
| Broad sparse coverage | 32 | $0.0303 | $0.2546 | 10 |
| Left wing missing | 21 | $0.0224 | $0.1354 | 20 |
| Right wing missing | 20 | $0.0342 | $0.1250 | 22 |

When a wing was missing, Kahale priced all held-out contracts but
missed by as much as $0.79. In the intentionally inconsistent-mid
witness, raw Kahale retained three of five anchors; the bid/ask
convex fit kept all five by moving the ATM premium from $9 to $8.50
inside its spread. These are synthetic results, not market validation
or a recommendation to replace convex repair.

## Run

```text
fpm run --profile release kahale_smile < fixtures/kahale_demo.txt
fpm test --profile release test_kahale
```

The demo header is `F shift T discount anchors queries expwing first last`
(use 0 for automatic cutoffs). Then supply `strike bid ask mid` in
undiscounted call-premium units, followed by `side strike` query rows.
`FIT` reports both fit statuses and retained indices; `QUERY` reports
Kahale price, digital, IV/status and baseline price if covered.

See [full benchmark](../benchmarks/kahale.json) and
[comparison script](../tools/check_kahale.py). The optional
[QuantLib driver](../tools/kahale_quantlib.cpp) builds against 1.44
with `c++ -O2 -std=c++17 tools/kahale_quantlib.cpp -lQuantLib -o kahale_quantlib`.
The reference tools are not build dependencies. Verification used
Linux; native Windows was not tested.
