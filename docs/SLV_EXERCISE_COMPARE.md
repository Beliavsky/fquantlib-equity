# Compare early exercise under local volatility and calibrated Heston SLV

This is a **qf-equity extension**, not a new QuantLib port. European
option prices constrain terminal distributions, but need not determine
continuation values along an exercise schedule. This benchmark calibrates
Heston SLV to a supplied synthetic local-volatility surface and prices the
same European and Bermudan contracts in each model.

Report separately the European gap E(SLV) − E(LV) and the premium gap
[B(SLV) − E(SLV)] − [B(LV) − E(LV)]. Their sum equals the raw Bermudan price
gap. Do not treat the entire raw gap as an exercise effect, and do not
interpret the premium gap as a pure model effect if it is not stable across
grid and calibration refinements or if European repricing is inadequate.

The synthetic tests use a supplied spot/time target, a fixed Heston
parameter set, and common rates and exercise dates within a comparison.
Reference local-volatility prices come from QuantLib 1.41's independent
one-dimensional engine. Checks resolve the European and Bermudan
components independently and rerun with a finer pricing grid and a
second particle seed. This does not estimate a market-wide model bias.

```sh
fpm run --profile release slv_exercise_compare -- fixtures/slv_exercise_compare.txt
python tools/check_slv_exercise_compare.py PATH_TO_SLV_EXERCISE_COMPARE
```

The input rows are:

1. `NT NS NK N ND STEPS PATHS BINS SEED SLV_NX SLV_NV LV_NX NSTEPS_FD`.
2. `SPOT T R Q V0 KAPPA THETA SIGMA RHO`.
3. `NT` times, and `NS` target absolute spot knots on the next line.
4. `NT` rows of `NS` local volatilities.
5. `NK` absolute spot knots for the calibrated leverage table.
6. `ND` early exercise times (omit if zero); expiry is implicit.
7. `N` rows of `C/P STRIKE`.

The pure Fortran comparison is `qf_slv_exercise_compare:compare_slv_exercise`;
it takes an already calibrated leverage table and the original local-vol
grid. The CLI projects leverage with the current-time convention. No option
prices are passed to calibration. All prices are per share/index unit.

## Results

The [six-contract benchmark](slv_exercise_compare_results.csv) uses spot 100,
one-year expiry, and exercise on days 91, 182 and 274. For puts the flat
rate/yield are 8%/2%; for calls they are 2%/8%. These deliberately distinct
settings make early exercise material and do not describe one contemporaneous
market strip. Coarse SLV grid 288×96×288, fine 480×144×480, corresponding
local-vol spot grids 400 and 640. The 120-step, 65,536-particle calibrations
use seeds 71 and 111.

- The largest fine-grid European gap was $0.00838 per share.
- Put SLV-minus-LV premium gaps were +$0.0400, +$0.0775 and +$0.1218.
- Call gaps were −$0.0858, −$0.0702 and −$0.0428.
- Grid refinement moved the premium gap by at most $0.00079; changing
  calibration seed at the finer grid moved it by at most $0.00127.
- The native LV early-exercise premiums agreed with the independent
  QuantLib LV premiums within $0.00150.

The signs above are properties of these panels, not a general ranking of
local volatility and SLV.
