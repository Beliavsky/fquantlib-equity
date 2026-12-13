# Heston SLV particle leverage calibration

This is a **targeted QuantLib port** of equal-count particle projection
from [HestonSLVMCModel](https://github.com/lballabio/QuantLib/blob/v1.41/ql/models/equity/hestonslvmcmodel.cpp)
and the [SLV step](https://github.com/lballabio/QuantLib/blob/v1.41/ql/processes/hestonslvprocess.cpp).
It holds Heston parameters fixed and builds a leverage table from a supplied
local-volatility surface. It does not fit option quotes, infer a local-volatility
surface, or calibrate the Heston parameters.

At each time, the algorithm groups particles by spot and estimates conditional
variance in equal-count buckets. It divides the target local volatility by
the square root of that variance, then resamples the bucket results to a common
absolute-spot grid. This fixed grid and the Philox antithetic random numbers
are native choices; results are not bit-for-bit QuantLib calibrations. The
spot transition uses the QuantLib trapezoid/QE step at frozen leverage, not
an exact martingale step. The largest empirical forward deviation is reported.
Variance independent of shocks is handled analytically.

The default evaluates the numerator at the new time, aligning it with the
particle variance estimate. `LAG=1` instead uses QuantLib 1.41's old-time
numerator and spot-constant initial leverage. The deterministic time-varying
test distinguishes the conventions: at t=0.25 the aligned L is 0.85966384
versus 0.73685472 with the lag on a quarterly grid.

```sh
fpm run --profile release heston_slv_calibrate -- fixtures/heston_slv_calibrate.txt
```

Input records:

1. `NT NS NK N STEPS PATHS BINS SEED LAG NX NV NSTEPS`: local-volatility
   dimensions, number of output spot knots and queries, particle settings,
   and price-grid resolutions.
2. `SPOT T R Q V0 KAPPA THETA SIGMA RHO`.
3. `NT` target times, then `NS` absolute spots on the next line.
4. One row of `NS` target local volatilities per target time.
5. `NK` increasing positive absolute spot knots for calibrated leverage.
6. One `C/P STRIKE MATURITY` per European query. No option prices enter calibration.

The pure API is `project_heston_leverage` in `qf_heston_slv_calibration`.
Use the returned `leverage` surface with the European or Bermudan SLV pricer.
Interpolation and wings follow the supplied-leverage conventions. The output
counts how many fixed spot knots fell outside available particle-bucket
centers, where leverage is extended constantly. There is no independent
variance identification in those wings. Invalid inputs, near-zero conditional
variance, and out-of-domain leverage produce a status rather than silently
clipping the estimate. Use careful grid and seed checks; more particles do
not guarantee a smaller finite-grid pricing error.

## Independent checks

```sh
python tools/check_heston_slv_calibration.py PATH_TO_HESTON_SLV_CALIBRATE
```

The focused Fortran test checks two fixed-shock transitions against QuantLib
1.41, the deterministic time-alignment identity, seeded repeatability, and
input rejection. The Python verifier takes independent reference European
prices from QuantLib's one-dimensional local-volatility finite-difference
solver. It checks six prices at strikes outside both input and calibration
spot grids, two seed choices, and both timing conventions.

On the synthetic $100 spot fixture, aligned held-out price RMSE was
$0.0151 with 32 steps and 16,384 particles. At the same settings, a lagged
numerator gave $0.0494 RMSE. The 120-step, 65,536-particle runs gave
$0.0100 and $0.0058 RMSE with two seeds; their largest absolute errors were
$0.0158 and $0.0083 per share. These comparisons do not isolate the time
and sample-size changes from each other, and are not a market-data test.

For a seed-free alternative, see [deterministic Heston SLV calibration](HESTON_SLV_FDM.md).
The particle implementation and its defaults are unchanged.
