# Batched American fixed-point pricing

**qf-equity extension, not a new QuantLib port.** The underlying
fixed-point pricing core remains the [QuantLib 1.41 port](QDFP_QUANTLIB_PORT.md).
The strip interface reuses its normalized exercise boundary over
multiple option strikes with shared model inputs.

For a put in the flat Black–Scholes–Merton model with continuous
dividend yield, the stock boundary is strike times a normalized
boundary. The normalized curve is a function of time, rate, yield and
volatility. For calls, put–call duality exchanges the roles of rates and
dividend yields. A strip solves at most two boundary curves (one per
side with early exercise), and can use one if the rate equals the yield.
Each individual price still needs its own early-exercise premium
integral. The batch uses a common normalized seed convention; if
the shared solve or quadrature fails, it tries the scalar pricing
route for that row. A successful result still reports the
approximate exercise boundary in original spot units.

## Interface

```sh
fpm run american_qdfp_strip -- 100 1 .05 .02 .25 fixtures/example_qdfp_strip.csv
```

Arguments are spot, years to expiry, risk-free rate, continuous
dividend yield, volatility, and a CSV with header `id,side,strike`.
The side field is C or P. Output rows retain the original input order.
No file is needed to use the Fortran API:

```fortran
! side(:) and strikes(:) must have the same size.
results = qdfp_strip(side, spot, strikes, years, rate, yield, vol)
```

`qdfp_strip` is `pure` and returns an array of `qdfp_result` records,
one per strike. It accepts mixed rights, unsorted strikes, duplicates
and empty strips. A shape mismatch gives a result array shaped like
the strikes with invalid statuses. Invalid rows are isolated. The
scalar `qdfp_price` is still `pure elemental`; call it directly for
heterogeneous inputs. A smile with a different volatility for each
strike does **not** share an exact boundary. Fixed cash dividends,
dated curves, strike-dependent volatility, volatility clocks,
implied volatility and Greeks are outside this batch API.

## Accuracy, ordering and speed

The tests compare 264 mixed contracts from six flat markets with
independent QuantLib 1.41 prices, including no-early-exercise limits
and both fixed-point formulas. The maximum raw difference from
QuantLib was 4.93e-11 per share. Tests also check equivalence to the
scalar port, exercise boundaries in original units, input-order
invariance, and propagation of invalid statuses.

In the common model, immediate exercise of an in-the-money put
at one strike implies immediate exercise at higher strikes, assuming
nonnegative rates. A strike increase adds its full amount to immediate
exercise value but at most that amount to the value of waiting.
The analogous in-the-money call ordering runs toward lower strikes.
The tests check put/call ordering at the **computed approximate
boundary**, not by looking for prices merely near intrinsic. Batch
pricing does not short-circuit prices inferred to be in the exercise
region: neither the computed boundary nor the premium integration is
an exact exercise-decision rule.

```sh
fpm run qdfp_strip_benchmark --profile release
```

The benchmark mixes both rights in three markets, with 16, 64 or 256
strikes **per side**. It times the native release binary after setup,
not CSV I/O or compilation. Representative Linux observed speedup:
about **8×**, **10×**, and **12×** at 16, 64, and 256 strikes per side. A
single price does not benefit from sharing. The exact speedup depends
on strip size, the fraction of contracts that need a boundary, and
how much time the per-strike premium integrals take.

Regenerate the independent reference and run the CSV integration check:

```sh
python tools/generate_qdfp_strip_fixture.py fixtures/qdfp_mixed_strips_quantlib_141.csv
python tools/test_american_qdfp_strip.py --profile release
```

Only fixture regeneration requires the QuantLib 1.41 Python bindings.
