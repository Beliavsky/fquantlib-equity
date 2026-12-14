# Variance-swap replication

This is a targeted Fortran port of
[QuantLib 1.44 ReplicatingVarianceSwapEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/forward/replicatingvarianceswapengine.hpp).
It prices a finite piecewise-linear approximation to the log contract using
a strip of European puts and calls of the **same expiry**. It accepts actual
discounted premiums, rather than requiring an implied-volatility surface.
A separately named mode reproduces QuantLib's carry convention.

```sh
fpm run --profile release variance_swap_replication < fixtures/variance_swap_replication.txt
```

The fixture reproduces the example in QuantLib's test suite, from *A Guide to
Volatility and Variance Swaps* (Demeterfi, Derman, Kamal and Zou). It gives
annualized decimal variance 0.04188857423, equivalent to 20.4667% volatility.
For a long 50,000 cash units per unit of decimal variance at a variance strike
of 0.04, the present value is 93.27167.

## Interfaces

The native module is `qf_variance_swap`. Supply both strips in strictly
increasing order. The last put and first call must have the same strike,
the split strike B. Both premiums at B are used. Strikes are positive and
premiums are nonnegative and in cash per underlying unit;
`maturity` is in years. `dk` is **only** the distance from the last
quoted strike to the synthetic secant endpoint at each wing. Interior
strikes need not be evenly spaced. Endpoint strikes are used only to
calculate weights; no premium is required there.

- `replicate_variance_swap(forward, discount, maturity, dk, put_strike, put_price, call_strike, call_price)`:
  uses the supplied expiry forward, consistent with the European option
  premiums and deterministic carry (including continuous yield). The forward
  and split strike need not coincide.
- `replicate_variance_swap_ql(spot, discount, ...)`: instead uses spot divided
  by the funding discount in the carry term. The two modes are identical when
  the forward is spot divided by the funding discount. Use the native
  forward-based mode if dividends make the forwards differ; compatibility mode
  preserves the upstream result, not an economic dividend adjustment.
- `variance_swap_weights`: returns the put and call holdings in the same
  order as the arrays. The result separates the annualized put and call
  contributions and the carry correction.
- `variance_swap_pv`: multiplies (fair variance minus strike variance)
  by discount and signed cash notional. It takes variance, not volatility or
  volatility points.

The CLI takes the number of cases followed by, for each case, one header
`spot forward discount maturity dk strike_variance signed_notional nputs ncalls`,
then the put rows and call rows, each as `strike premium`.
The CSV gives the native and QuantLib-compatible results side by side.
`qf_invalid` (1) returns NaN for invalid inputs, including duplicate strikes,
a mismatched split strike, or a left synthetic endpoint at or below zero.
QuantLib's nominal clamp to zero would enter the singular log payoff.
`qf_outside_bounds` (2) reports a negative finite estimate without clipping it.
Status 0 does not certify that a quote strip is free of arbitrage.

## What is replicated

Use the convex payoff
`g(s) = (2/T) * [(s-B)/B - log(s/B)]`. Moving out from B, the changes
in its absolute secant slopes give the put and call weights. The extreme
secant slopes are continued linearly outside the observed strikes. This
does not assume zero prices or zero tail probability at the outer strikes.
Divide the weighted discounted premiums by the discount, then add
`(2/T) * [log(F/B) - (F-B)/B]`. With continuous strike coverage, this
recovers the expectation of the normalized log contract. Its identification
with continuous realized variance requires a strictly positive continuous
underlying with deterministic carry and suitable integrability. This port
does not adjust for jumps, discrete monitoring, seasoned or capped contracts,
fixed cash dividends, or settlement conventions. For the Cboe calculation from
bid/ask quotes, see [VIX from option quotes](VIX.md).

## Verification and sensitivity

The optional `tools/variance_swap_quantlib.cpp` and
`tools/check_variance_swap.py` reproduce the checks in
`benchmarks/variance_swap.json`. QuantLib 1.44 and SciPy are reference-only;
the native FPM build has no such dependency.

- 144 QuantLib-compatible cases (including negative funding, nonzero yield,
  one-strike, irregular, and regular strips): maximum variance difference
  1.6e-15, PV difference 7.9e-11. Twelve additional cases were checked against
  independent numerical integration of the piecewise payoff.
- Synthetic downside mixture, one-year maturity, spot 100. The exact
  continuous log-contract equivalent is **26.648%**. A 20–250 strip in
  one-point increments gives **26.650%**, or **26.752%** in five-point
  increments. Narrowing the same fine strip to 85–115 gives **19.549%**.
  Removing only strikes below 85 gives **21.055%**; removing only strikes
  above 115 gives **25.477%**. Percentages are square roots of annualized
  variance, not option implied volatilities.
- In the flat 20% comparison, the wide fine strip gives **20.005%** and the
  narrow fine strip gives **17.411%**. Finer spacing does not repair missing wings.
