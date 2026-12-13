# LiRS implied-volatility inversion

This **targeted QuantLib 1.41 port** adapts
[LiRS and its RS initial approximation](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/blackformula.cpp)
for unshifted Black implied volatility. Existing `bsm_implied_vol` and
default `option_chain` behavior still use Brent.

```sh
fpm run --profile release option_chain -- fixtures/example_chain.csv --lirs
fpm run --profile release lirs_benchmark
```

The input and output CSV schemas are unchanged. For Fortran callers,
`bsm_implied_vol_lirs` is pure elemental and takes the same inputs as
`bsm_implied_vol`. It returns `lirs_iv_result`: `iv` is the ordinary IV
result, `iterations` counts fast-path fixed-point steps, and
`used_brent` reports whether an interior quote needed the fallback.
Boundary cases can return without running either solver.

The port uses the directly quoted out-of-the-money time value, normalized
by the discount factor times the smaller of forward and strike. It does
not form a unit-valued intermediate that can round away a tiny premium.
For in-the-money quotes we subtract intrinsic; if the input quote already
rounded to intrinsic, no inversion can reconstruct the lost time value.
The fast path uses a guarded RS seed, LiRS iteration, and an OTM relative
repricing check. Tiny premiums, extreme inputs, or unverified candidates
go through Brent. Status and quote-uncertainty conventions are shared.
This is not a shifted-lognormal solver.

## Verification and speed

```sh
python tools/check_lirs.py PATH_TO_OPTION_CHAIN
```

The verifier uses mpmath for independent Black prices and QuantLib Python
1.41 to compare LiRS solutions where its quote normalization retains time
value. The 339 test quotes matched Brent's status on every row; usable IVs
agreed with Brent within 3.6e-14 and 264 QuantLib solutions agreed within
9.1e-13 in decimal volatility. Nine one-day OTM wing cases also recovered
the input volatility numerically. Some are flagged ill-conditioned under
the existing quote tolerance, as they would be with Brent.

Two identical synthetic input panels of 1,201 quotes were timed in-memory
with GNU Fortran `-O3`, excluding CSV work. The LiRS path including fallback
was about 1.9x faster on the ordinary panel and 1.4x faster on a wider panel.
The fast-path result depends on the expiration and strike mix. These
measurements are not end-to-end CSV throughput or Windows measurements.

Also fixed: the Bermudan GJR-GARCH input guard no longer triggers a spurious
floating-point exception when GNU optimization lowers a combined strike
minimum reduction under invalid-operation traps. Pricing formulas are unchanged.
