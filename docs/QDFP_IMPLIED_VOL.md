# Fixed-point-confirmed American implied volatility

This is a **qf-equity extension**, not a QuantLib API port. It combines the
existing native QdFp American price with a Ju–Zhong starting estimate.
The returned IV comes from a fixed-point price bracket, never from an
unchecked Ju–Zhong quote fit. The same fallback solver is available without
seeding for comparison.

```fortran
use qf_qdfp_iv, only: qdfp_iv_result,qdfp_implied_vol
type(qdfp_iv_result) :: fast, cold
fast = qdfp_implied_vol(side,spot,strike,t,r,q,quote)
cold = qdfp_implied_vol(side,spot,strike,t,r,q,quote,seeded=.false.)
```

The API is pure elemental. It uses year fractions and flat, continuously
compounded nonnegative funding and dividend yields. It covers American
exercise from today; there are no fixed cash dividends or discrete exercise
dates. The default vol cap is 400%, subject to the QdFp price domain.
Negative funding rates or negative dividend yields are outside
the supported QdFp domain; a negative *difference* `r-q` is allowed.

- `vol` is the midpoint of `[vol_lo,vol_hi]`. Both endpoints have actual
  QdFp prices `price_lo,price_hi`, bracketing the supplied quote. The default
  maximum half-width is 0.025 volatility points (0.00025 in decimal vol);
  both endpoint prices must also be within 0.001 for a 100-dollar spot/strike
  scale, proportional to `max(spot,strike)`. Override with `vol_tol=`
  (decimal vol) and `price_tol=` (same currency units as the quote).
- The centered result does not promise a unique root of the exact pricing
  model. It is a numerical bracket for the native fixed-point approximation,
  assuming local monotonicity. It is not a bid–ask band or confidence interval.
- The seeded route reprices the Ju estimate once, uses its price sensitivity
  to propose a correction, then checks the QdFp prices on both sides. If it
  cannot confirm the bracket, the safeguarded solver reuses the valid trial
  prices and continues. The cold route starts without the Ju estimate and
  applies the same tolerances and fallback kernel.
- `positive_vol_evals` counts all positive-volatility native QdFp price
  calls (including failed trials); zero-volatility lower-bound evaluation
  and Ju work are not counted there but are included in CPU timings.
  `route` distinguishes confirmed seed, full solve without a seed, and a
  seeded attempt that continued through the full solver.
- At the deterministic lower bound there is **no IV** (`qf_at_lower`).
  For in-the-money contracts with possible exercise, a premium less than
  0.0001 per 100 units of spot/strike scale above that floor is also not
  assigned an IV (`qf_ill_conditioned`). This safeguard is independent of
  solver tolerances; it is a practical numerical screen, not a universal
  bound on QdFp accuracy. There is also a near-flat local sensitivity screen.
  Expiry, outside bounds, unsupported inputs, and failed solves have their
  own statuses; check `status` before using the result.

In one floor-adjacent put (spot 57.38185, strike 100, rate 7%, yield 10%,
one year), the target was only about $0.00000071 above immediate exercise.
Native numerical prices produced separate apparent roots near 18.74% and
25.68%. Two tight *local* brackets would have made both look convincing.
Both modes now report that quote as ill-conditioned rather than selecting
an IV based on the starting guess.

Run `fpm run --profile release american_qdfp_iv_benchmark`. Both modes invert
the same 297 synthetic QuantLib high-precision QdFp quotes from the
[Ju–Zhong benchmark](JU_ZHONG.md); a tighter cold solve checks the returned
midpoints on the common successful rows. Timing includes failed/out-of-range
quotes and both pricers, not just the fixed-point call count.

## Recorded comparison

| Path | IVs returned | Lower bound / ill-conditioned | QdFp price calls | Median CPU time per input |
|---|---:|---:|---:|---:|
| Ju-seeded | 243 | 30 / 24 | 680 | 412 µs |
| Cold, same tolerances | 243 | 30 / 24 | 2,741 | 1,519 µs |

The warm and cold paths succeeded on the same rows. Among the 243 successful
warm results, 231 passed the short fixed-point bracket check and 12 needed
the full solver. The largest difference from the tight cold reference
was 0.0194 volatility points. Across the successful early-exercise-capable
contracts, mean native QdFp calls were 2.95 warmed versus 11.33 cold.
This is one optimized Linux run; timing is not a portable guarantee.
See [the raw benchmark](../benchmarks/american_qdfp_iv.txt).
