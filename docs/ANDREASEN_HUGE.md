# Piecewise-constant Andreasen–Huge calibration

**Targeted QuantLib 1.41 port.** The
[upstream implementation](https://github.com/lballabio/QuantLib/blob/v1.41/ql/termstructures/volatility/equityfx/andreasenhugevolatilityinterpl.cpp)
fits a piecewise-constant variance coefficient in normalized log strike,
with breaks at midpoints (geometric means in strike). It makes one
implicit forward step per calibration expiry. This port accepts European
call premiums directly; convert puts with the supplied discount and
forward. It starts from the normalized intrinsic payoff and solves on a
common log-forward-moneyness grid. The pure Fortran API is in
`qf_andreasen_huge`; there is no QuantLib runtime dependency.
See [attribution](../licenses/quantlib-andreasen-huge.txt).

## What is native

This is a port of the piecewise-constant calibration and query
algorithm, not a drop-in reproduction of QuantLib’s numerics. The mesh
uses its own asinh concentration at the forward kink, fixed endpoints,
an exponential-fitted stencil that preserves affine strike payoffs, and
piecewise-linear *price* interpolation in normalized strike to avoid
spline overshoot. Its bounded damped least-squares algorithm uses tangent
solves rather than numerical differences. It fits call prices, not mid
IV residuals, so each expiry’s normalization is constant across strikes.
It does not fit bid–ask boxes, extrapolate beyond the price grid or last
expiry, or provide local-volatility fallback values in unsupported wings.

To query an interior date, start from the preceding **calibrated** date,
not the last queried date. For implicit resolvent `R(h)=(I-hA)^(-1)`
and slab-start price `c0`, the current price is `c=R(h)c0` and the
time derivative is `R(h)Ac`. Local volatility uses that extra solve and
grid strike curvature. The fitted slab coefficient itself is **not** the
returned local volatility. At interior fitted dates local volatility
uses the right-hand slab. An uninformative curvature returns a missing
local-vol result with independent status, not a made-up volatility.

## Run

```text
fpm run --profile release ah_surface -- fixtures/andreasen_huge_panel.txt
```

Input is whitespace-delimited: one row `EXPIRY_COUNT QUERY_COUNT GRID_NODES`;
for each fitted expiry a header `YEARS FORWARD DISCOUNT STRIKE_COUNT`
followed by `STRIKE CALL_PREMIUM` rows in ascending strike order. Fit dates
must strictly increase. Then supply one `YEARS FORWARD DISCOUNT STRIKE`
row per query, in any order. Output gives prices, the AH local-vol value,
and the existing eSSVI fit evaluated on the same training inputs.
An eSSVI query before the first fitted expiry is not included in this
comparison. AH price and local-vol statuses are available separately in
the Fortran API; the CLI prints NaN for an unavailable local-vol result.

`fit_andreasen_huge` returns the surface and per-expiry training RMS,
iteration counts, convergence and bound flags. An overall successful fit
can still have a slice that stalled or finished at a bound; inspect these
diagnostics rather than treating the call-price fit as exact.
`ah_build` builds without calibration from supplied slab coefficients,
and `evaluate_andreasen_huge` queries either kind of surface.

## Verification

Two continuous-space analytic fixtures verify one implicit step,
its local-vol derivative, and a two-coefficient skew with nonzero carry.
The tests also verify order independence, parity, recovering a separately
generated two-slab surface, and rejection beyond the last expiry.
`tools/check_andreasen_huge.py` compares 84 spot/expiry locations against
QuantLib 1.41 (calls and local volatility) on two synthetic surfaces.
Maximum differences were 0.000685 in call-price units and 0.000288 in
decimal local volatility. Python/QuantLib are needed only to replay the
reference comparison.

## SPXW holdouts: 2023-08-25

[Official Cboe DataShop sample 217](https://datashop.cboe.com/download/sample/217),
SPXW PM-settled paired quotes at 15:45 ET and end of day. Six expiries and
25 eligible strikes per expiry were selected per snapshot. Both models
used the same OTM mids converted to calls, Treasury proxy discounts and
forwards estimated by put–call parity from training strikes only.
For the whole-expiry holdout, neither model nor the parity fitter saw
quotes at the missing expiry; its forward was log-interpolated between
adjacent training expiries. All holdouts shown were scored by both models.

| Snapshot | Holdout | Out-of-sample RMSE AH / eSSVI | Inside bid–ask AH / eSSVI |
|---|---|---:|---:|
| 15:45 | 36 strikes, primary split | 0.067 / 0.302 | 34 / 18 |
| 15:45 | 36 strikes, alternate split | 0.164 / 0.345 | 35 / 20 |
| End of day | 36 strikes, primary split | 0.082 / 0.308 | 34 / 24 |
| End of day | 36 strikes, alternate split | 0.083 / 0.336 | 36 / 27 |
| 15:45 | All 25 strikes at 2023-11-17 | 1.602 / 0.496 | 3 / 10 |
| End of day | All 25 strikes at 2023-11-17 | 1.603 / 0.476 | 5 / 15 |

RMSE is vs the held-out OTM quote midpoint, in index points. A 2,049-node
repeat preserved all six rankings. A few real-data slabs failed the
strict optimizer convergence criterion; see the training RMS and flags
in the aggregate JSON. This is one date, not evidence of a general
winner. AH fit the held-out strikes better in this panel; eSSVI
interpolated the missing expiry better.

Reproduce using the original ZIP, which is not bundled:

```text
python tools/benchmark_andreasen_huge_spxw.py SAMPLE_217.zip AH_SURFACE_EXE EUROPEAN_PARITY_CHAIN_EXE
```

Aggregate results: [1,025 nodes](spxw_andreasen_huge.json) and
[2,049 nodes](spxw_andreasen_huge_2049.json).
