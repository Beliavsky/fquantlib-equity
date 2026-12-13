# European implied-variance to local-volatility round-trip

This is a **qf-equity extension**, not a new QuantLib port or an adapter
for fitted market surfaces. It links the standalone Dupire query to the
finite-difference pricer in a full-domain synthetic benchmark.

```sh
fpm run --profile release dupire_roundtrip
fpm test --profile release test_dupire_roundtrip
```

The benchmark starts at spot 100 with integrated rate
`R(t)=0.055*t+0.02*t**2` and integrated continuous yield
`Q(t)=0.015*t-0.005*t**2`. Thus `D(t)=exp(-R(t))` and
`F(t)=100*exp(R(t)-Q(t))`. Both lognormal components have the same forward.
Their weights are 90% and 10%. Both start at 20% volatility; at 0.125 years
the 10% component switches to 60%. The weighted sum of European Black
prices is the exact pricing reference.

1. Invert the mixture's out-of-the-money Black premium for total implied
   variance. The benchmark works in log-premium units, so the inverse
   does not lose the signal to underflow at the edges of the PDE grid.
2. Apply `qf_dupire:dupire_from_strike_variance` to create the local-volatility
   table. The time difference moves the strike with the forward. The
   table spans log-forward moneyness from -4.8 to +4.8, using 1,200
   moneyness intervals and 200 time intervals from just after the switch
   through expiry 1.25. Before the switch the input implied variance is
   flat in moneyness and the Dupire derivative is analytic. The later
   stencil starts from the right of the switch; the benchmark rolls back
   with time grids aligned to 0.125 years, so no sample falls in the
   one-micro-year interval between the switch and first table row.
   Outside the supported table domain the callback returns an error
   sentinel rather than silently extrapolating.
3. Bilinearly interpolate the local-volatility table and solve the PDE for
   `X=S/F(t)`. Under the tested deterministic carry, `X` has zero drift,
   and its terminal strike is `K/F(T)`. Multiply its normalized option
   value by `D(T)*F(T)` to obtain currency price. The solver reads the table
   through `qf_fd:local_vol_fd_price_with_context`, a pure callback
   interface that passes an explicit read-only rank-two real array
   `context(:,:)` rather than relying on global state or a closure.
4. Compare European calls and puts at expiries 0.75 and 1.25 years and
   strikes 85, 105, and 130. The three reported PDE sizes are 180, 540, and
   1,080 intervals on each axis. The test checks put-call parity and that
   the largest pricing error falls as the PDE grid is refined. At the
   same 1,080-interval PDE grid, the demo also reports the result with only
   400 moneyness intervals in the coefficient table. That separates the
   effect of table resolution from that of the pricing grid.

The exact density-weighted mixture local volatility is used only to check
the tabulated coefficients, not as the input to the post-switch PDE.
This test does not supply a market convention for pre-first-expiry or
wing extrapolation, cash jumps, or how the fitted smile moves under
spot shocks. Those choices are still needed before connecting a fitted
eSSVI surface to American pricing.
