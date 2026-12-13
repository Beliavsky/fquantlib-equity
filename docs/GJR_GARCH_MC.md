# Discrete GJR-GARCH European Monte Carlo

This is a **qf-equity extension**, not a translation of QuantLib's GJR-GARCH
diffusion Monte Carlo engine. It simulates the discrete variance recursion
described in [the Edgeworth guide](GJR_GARCH.md), using the same model and
market inputs. It provides a reference or fallback when a strike is poorly
priced by the fast analytic approximation.

```sh
fpm run --profile release gjr_garch_mc_strip -- fixtures/gjr_garch_mc_strip.txt
```

The first input line is `N STEPS SPOT DISCOUNT YIELD_DISCOUNT PAIRS SEED`.
The second is `INITIAL_VARIANCE OMEGA ALPHA BETA GAMMA LAMBDA`; each following
line is `C strike` or `P strike`. Prices are present values. The two expiry
discount factors determine the total carry. Inputs use per-step variance and
an integer step count, not an annualized variance or time in years.

For Fortran, use `qf_gjr_garch_mc:gjr_garch_mc_strip` (pure) or
`gjr_garch_mc_european` (pure elemental). Default 65,536 antithetic pairs and
seed 42. The optional seed is `integer(int64)` and accepts unsigned 32-bit
values including zero. Pass 2–1,000,000 pairs and 0–2,520 steps, subject to a
combined work budget: `pairs * (steps + 2 * strikes)` must not exceed
100 million for stochastic paths. All contracts share the same antithetic
paths. Each path simulates through the penultimate step; a Black price at
the conditional variance integrates out the last Gaussian shock. This
uses the model's recursion without a diffusion time-step approximation.

`standard_error` uses the sample variance of **pair averages**, not the
two constituent paths as independent observations. The reported number of
pairs is zero in analytic limits (expiry, one step, deterministic variance),
where the exact price also has zero standard error. This implementation does
not discard, truncate or substitute extreme simulated paths: if a path
exceeds the numerical range, the strip returns nonconvergence instead.
Invalid inputs return no prices.

For an early exercise decision see [one-date Bermudan GJR-GARCH](GJR_GARCH_BERMUDAN.md).

Each returned standard error is **per contract**. Prices across strikes
are correlated, so do not add errors in quadrature for a spread or portfolio.
A very rare payoff can also produce a deceptively small reported error if
few paths reach its region. Use a larger run or a second seed where the tail
price matters. No early exercise or cash dividend event handling is included.

## Verification

```sh
python tools/check_gjr_garch_mc.py PATH_TO_GJR_GARCH_MC_STRIP
```

The verifier needs NumPy and SciPy only. It checks seeded price and paired
standard-error calculations, exact two-step quadrature, and independent
simulation of the discrete recursion across both sides, four expiries and
two parameter sets.
