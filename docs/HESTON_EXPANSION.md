# European Heston expansion engine

This is a targeted port of [QuantLib v1.41 HestonExpansionEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/hestonexpansionengine.cpp),
not a different stochastic-volatility model. LPP2 and LPP3 approximate Black
implied volatility by a polynomial in log-strike over forward. Forde uses
a short-time approximation for implied variance. All three feed the
result through the Black forward formula. See
[upstream license and attribution](../licenses/quantlib-heston-expansion.txt).

`qf_heston_expansion` exports method selectors `heston_lpp2`,
`heston_lpp3`, and `heston_forde`, as well as:

- `heston_expansion_price(side,s,k,t,r,q,model,method)` for a contract.
- `heston_expansion_price_strip(side,s,k,t,r,q,model,method,out)` for an
  array of strikes and call/put sides sharing maturity, spot, market
  inputs, and Heston parameters.
- `prepare_heston_expansion(s,t,r,q,model,method)` and
  `evaluate_heston_expansion(state,side,k)` to cache the common
  coefficients and evaluate a scalar or array of strikes.

The result contains price, implied vol, status, and a flag when QuantLib's
polynomial floor was applied (the floor is on variance for Forde). A floor
is not evidence that the approximation is good. The expansion reports no
error estimate or arbitrage guarantee. No method switches silently to a
different engine. When there is no stochastic variance the Fortran pricer
uses the exact deterministic-variance Black limit. At expiry it returns
intrinsic with `qf_expired` and no implied volatility.
To avoid badly conditioned coefficient evaluations, the Fortran port
rejects stochastic LPP cases with kappa×time outside [0.02, 30] or with
both variance inputs below 1e-8. Forde requires initial variance at least
1e-8. These are numerical input guards, **not accuracy bounds**.

## Try it

```text
fpm run --profile release heston_expansion_strip < fixtures/heston_expansion_strip.txt
fpm run --profile release heston_expansion_benchmark
```

The strip input contains a header `N S T r q v0 kappa theta sigma rho`
followed by N pairs `side strike` (1 for call, -1 for put). Rates and
yields are continuously compounded. Compare status and floor columns as
well as prices. Both demos are standalone; no QuantLib dependency.

## Speed and error

The independent C++ reference used the actual QuantLib 1.41 engines,
including their Black pricing step. All 1,296 comparisons (both sides)
matched within 9e-12 per share on the tested grid. That measures
translation fidelity, not accuracy relative to the Heston model.

The accuracy grid used spot $100, r=3%, q=1%, four variance-parameter
regimes, 7/30/90/365/730/1825 days, and nine strike/forward ratios from
0.75 to 1.25. Error was measured on the out-of-the-money side against
native Fourier. In the mild and equity regimes within 5% of forward,
LPP3 was within 0.41¢ across all 30 observations through 90 days.
Its worst error across the complete grid was $1.14/share. Forde was
within 0.42¢ on the 20 comparable points through 30 days, but missed
by up to $19.02 across the full grid. COS stayed within 4e-9 of Fourier
on this fixture. The accuracy CSV includes maturities in days,
and outcomes; the script declares the parameter grid.

On one Linux CPU, timing a repeated 101-strike one-year strip took
about 8 microseconds with reused expansion coefficients, 216 with
COS, and 10,917 with Fourier. The timing CSV gives all methods,
including scalar calls that recompute the expansion. These figures
are workload-specific, not a portable speed guarantee. Keep COS or
Fourier as the default; use a benchmarked approximation for screening
or warm starts, especially where shorter maturities and near-forward
strikes dominate.

`tools/check_heston_expansion.py FORTRAN_EXE QUANTLIB_EXE` reproduces the
price grid. Build the optional QuantLib executable from
`tools/heston_expansion_quantlib.cpp` with QuantLib 1.41 headers and
libQuantLib. To regenerate the coefficient source run
`tools/translate_heston_expansion_coefficients.py` against the pinned
upstream C++ file. Python is not needed for the native build.
