# No-arbitrage SABR smile

A targeted adaptation of QuantLib 1.44's
[`NoArbSabrSmileSection`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/experimental/volatility/noarbsabrsmilesection.hpp)
and its Doust density model. Given the SABR parameters for one expiry, it
returns vanilla prices, cash digitals, a continuous discounted density and
Black implied volatility where inversion is resolved. No fit to market quotes
or calendar-arbitrage constraint is implied. The existing Hagan fit and
finite-difference SABR engine are unchanged.

```text
fpm run --profile release noarb_sabr_strip < fixtures/noarb_sabr_strip.txt
```

The first input row is `forward T discount alpha beta nu rho count`.
Each following row is `side strike` (`1` = call, `-1` = put). Time is in
years; discount is a positive factor, not a rate. Pass an optional
`data/noarb_sabr_absorption.txt` path to the application if the current
directory is not the project root. The file contains 1,209,600 original
QuantLib Monte Carlo counts, not precomputed option prices. It is portable
text and loaded once; its generator checks the pinned upstream SHA256.
The standard run requires neither Python nor QuantLib.

In Fortran, `load_noarb_sabr_table` reads the counts, then
`make_noarb_sabr_smile` builds a reusable one-expiry distribution.
`noarb_sabr_price` and `noarb_sabr_diagnostics` are pure elemental.
Pass `with_iv=.false.` to skip IV inversion. A valid price may have an
unavailable IV, shown by a separate status; there is no silent fallback
to Hagan. At strike zero the right-limit digital convention returns the
discounted probability of a strictly positive forward for calls and
the discounted atom for puts. The density column is continuous only,
in inverse strike units, times the discount.

## Scope and numerical conventions

The supported inputs are positive unshifted forwards,
`0.01 <= beta <= 0.99`, `0.01 <= nu <= 0.80`, `|rho| <= 0.99`,
and `0.05 <= alpha*forward**(beta-1) <= 1.00`. This implementation requires
`1e-5 <= T <= 30` and supports zero strike explicitly. Joint density and
forward normalization use the Doust model's near-forward integration region;
the continuous density is zero outside the reported support. This is a
numerically truncated approximation, not a new exact SABR transition law.
When the internal forward cannot be solved to relative error `1e-10`, the
smile returns no convergence instead of enforcing parity on mismatched moments.
The conditional continuous distribution and the atom together carry unit
probability. Prices, digitals and density all use this same law.

## Comparison

The supplied benchmark compares 224 prices, digitals, and densities with
QuantLib 1.44 and independently integrates nine selected cases using SciPy's
scaled Bessel implementation. The largest QuantLib premium gap was
0.00000238 per share. Direct prices differ slightly from QuantLib because
the port integrates the same normalized support consistently and tighter
forward normalization is required.

The earlier extreme Hagan fixture used vol-of-vol 1.2 and is outside the
Doust domain. A comparable in-domain fixture uses forward 100, expiry two
years, initial relative volatility .40, beta .35, vol-of-vol .80, correlation
−.60, and strikes 10/15/20. The equal-spaced call butterfly was:

| Method | Butterfly (per share) |
|---|---:|
| Hagan expansion | −0.05362757 |
| No-arbitrage SABR density | +0.04569359 |
| Refined SABR finite differences | +0.02491467 |

Both density and finite differences avoid the negative butterfly. They do
not agree on its magnitude. To reproduce, run `tools/check_noarb_sabr.py`
with the native executable and table path, plus `--fd SABR_VANILLA_EXE` for
the PDE comparison (requires SciPy, NumPy, and QuantLib 1.44).

For a single-expiry fit with fixed beta and supplied implied-volatility
quotes, see [No-arbitrage SABR calibration](NOARB_SABR_CALIBRATION.md).
