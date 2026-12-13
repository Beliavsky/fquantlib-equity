# Andreasen–Huge vs. eSSVI in a common Bermudan pricer

**qf-equity benchmark extension**, not a QuantLib port. The experiment
compares native AH local volatility against eSSVI followed by Dupire.
It does not use the optional linear AH price interpolator as a source
of local volatility. No default pricing or calibration method changes.

Both surfaces fit identical European call premiums. Both go through
the same finite-difference solver with the same spot grid, time grid,
European and Bermudan payoffs, discount curve, and exercise dates.
Risk-free and dividend-yield rates are piecewise constant, derived
from the common input discounts and forwards. In between curve dates
the forward is log-linear. There are no cash dividends.

Both coefficient tables use the same time and log-moneyness mesh, with
separate left/right samples at expiry knots. Evaluation uses moving
forward moneyness; both surfaces are sampled at the same explicit
short-time floor and frozen outside the same log-moneyness wing.
These controls make the comparison reproducible but can alter European
repricing. No failed AH density query or failed eSSVI derivative is
silently replaced with an arbitrary volatility. The helper
`ah_local_vol_row` computes the same native adapter in batch at one time,
with an optional one-sided expiry limit.

## How to run

```text
fpm run --profile release ah_bermudan_compare -- fixtures/ah_bermudan_panel.txt
```

First line:
`N_EXPIRIES N_CONTRACTS N_DECISIONS SPOT SHORT_FLOOR WING AH_NODES FD_X FD_T`.
For each expiry, supply `YEARS FORWARD DISCOUNT STRIKE_COUNT`
then that many increasing `STRIKE CALL_PREMIUM` rows. Supply
`SIDE STRIKE` for each query (−1 put, 1 call), then one row per early
exercise time. The last calibration date is the pricing maturity.
Results include the European calibration-surface value (anchor),
European PDE price, Bermudan PDE price, and their difference (exercise
premium) for each surface. The anchor is neither a market quote
nor the output of the Bermudan pricer.

`tools/check_ah_bermudan.py EXE` runs the synthetic fixtures and compares
flat targets with independent SciPy Gaussian quadrature for one early
decision. To include the historical market panel, add
`--cboe SAMPLE_217_ZIP --parity EUROPEAN_PARITY_CHAIN_EXE`.

## Results and interpretation

At the synthetic skewed input, near-perfect fits to the European
training calls did **not** imply that the local-volatility rollbacks
exactly recovered those calls. After FD and AH-grid refinement, the
largest errors against each model's own European anchor were **$0.0667**
per share for AH and **$0.0153** for eSSVI. The largest difference between
the two early-exercise premiums was **$0.0106** per share. For the
synthetic at-the-money put, the premiums were $0.1411 vs. $0.1386.
A flat Black volatility input provided another sanity check:
the eSSVI-fed Bermudan matched independent one-decision quadrature
within **$0.0010** per share; the AH-fed benchmark was within **$0.072**,
largely reflecting its European round-trip discrepancy. A flat
Black smile is not a guarantee of a flat AH local-volatility table.

The [Cboe sample 217](https://datashop.cboe.com/download/sample/217)
test uses 2023-08-25 end-of-day SPXW European quotes. Bermudan exercise
is hypothetical, not a property of the listed SPXW contracts. Three
decisions at quarter-maturity spacing and ten hypothetical contracts
are identical across surfaces. Only aggregate results are bundled.

| Market replay | AH max European repricing error | eSSVI max European repricing error | Max Bermudan price gap | Max premium gap |
|---|---:|---:|---:|---:|
| Baseline: floor .019y, wing ±.12, AH grid 1,537 | 2.02 | 3.45 | 1.22 | 0.646 |
| Refine FD grid only | 2.00 | 3.44 | 1.24 | 0.645 |
| Also refine AH grid to 3,073 | 2.93 | 3.44 | 0.61 | 0.473 |
| Expand wing to ±.15 and use floor .022y, baseline grids | 0.43 | 1.87 | 1.24 | 0.457 |

All values in this table are index points. The market exercise-premium
differences were smaller than errors in European repricing, and were
sensitive to the calibration grid and extension rules. Refining the
backward pricing grid alone did not resolve the problem. The
market-based test does not establish a reliable premium difference
between two models that match the same European prices. Improve the
local-volatility round trip under explicit boundary rules before using
this result to choose a pricer.

See [full aggregate benchmark results](ah_bermudan_compare_results.json).
The source ZIP contains only the synthetic input fixture and aggregate
market statistics.
