# Deterministic Heston stochastic local volatility

A targeted adaptation of [QuantLib 1.44's HestonSLVFDMModel](https://github.com/lballabio/QuantLib/blob/v1.44/ql/models/equity/hestonslvfdmmodel.cpp)
for the log-variance transform and unit mixing. The calibration projects the
forward joint law onto the target local volatility:
`L(t,S) = local_vol(t,S) / sqrt(E[V(t) | S(t)=S])`.
Each predictor/corrector solve restarts from the same previous-time mass.
The calibrated table works with the existing Heston SLV backward pricer.
The particle method remains available and unchanged.

## Interfaces

Fortran: `qf_heston_slv_fdm::project_heston_leverage_fdm` is pure and returns
`slv_fdm_result`. Pass a table of *local volatility* (not implied volatility),
flat continuously compounded rates and yields, and a strictly increasing
calibration time grid starting at zero. Include desired forward valuation
times explicitly. The returned leverage uses linear interpolation in time and
spot and constant extrapolation, like the existing surface API. For zero
vol-of-vol the conditional variance is known; the code projects exactly
against it and evolves a one-dimensional spot distribution.

```text
fpm run --profile release heston_slv_fdm_calibrate -- fixtures/heston_slv_fdm.txt
```

Whitespace-separated input records:

1. `NT NS N NCAL NCX NCV CORRECTORS NX NV NSTEPS`: target table dimensions,
   number of European queries, calibration time count, calibration grid
   sizes, corrector count, and separate backward pricing grid sizes.
2. `SPOT R Q LOG_WIDTH VMIN VMAX TAIL_MASS V0 KAPPA THETA SIGMA RHO`.
3. The NT target times, the NS target spots, then NT rows of NS local volatilities.
4. The NCAL calibration times, then N lines of `C|P strike expiry_years`.

`NCX` must be odd; both grids allow 21–401 points. The fixed spot grid spans
`spot*exp(-LOG_WIDTH)` to `spot*exp(LOG_WIDTH)`, with a uniform log step.
The variance grid is uniform in log variance between `VMIN` and `VMAX`.
Use a first step at most .025 years with nonzero vol-of-vol and refine
the grid and time step together. `TAIL_MASS` (e.g. `1e-5`) is the probability
in each wing past which leverage is held constant instead of estimating a
poorly supported ratio. `forward_density_price` is an un-smoothed discounted
payoff sum over the discrete spot marginal on a matching calibration time;
it is `-1` for a query between calibration times. The independent backward
price is available throughout the calibrated interval.

## Discretization and scope

This is not a line-by-line port and does not reproduce QuantLib's mesh by
construction. It uses a fixed uniform log/log mesh instead of adaptive
remeshing, a positive moment-matched lognormal first layer integrated over the
cells, and conservative directional and mixed stencils. The CIR-direction
flux is fitted to the stationary log-variance density. The spot-direction
generator is fitted to the stock forward except at exterior faces. The method
uses damped directional steps at startup followed by modified Craig–Sneyd
splitting. Conditional moments use cell masses directly, so no further
variance Jacobian is applied. There is no mass renormalization and negatives
are not quietly clipped.

Diagnostics include raw mass, negative mass, stock mean, CIR mean and second
moment, CIR Laplace transform at 10, and mass in the two outer variance rows.
A result is rejected if a reported time departs from unit mass by more than
`1e-7`, exceeds `0.005` negative mass, or misses the stock forward by more
than 0.5%. These are rejection gates, not price error estimates. Refine and
widen the domain if edge mass, clipping, or price changes are material;
large correlation or a coarse variance grid can fail the checks.
Only entries through `completed_points` are initialized on a failed solve.
The returned leverage has the existing [.01,3] bounds, and counts
caps and constant wing extensions. Other variance transformations, non-unit
mixing, term-structured carry, and adaptive remeshing are not included.

## Verification

The regression checks Black–Scholes in the deterministic variance limit,
exact CIR marginal moments and Laplace transform, signed carry, repeated-run
identity, and rejection of a truncated grid. For the supplied synthetic
smile, `tools/check_heston_slv_fdm.py FDM_EXE PARTICLE_EXE` compares two
deterministic resolutions, two correlations, and four expiries to QuantLib
1.44's local-volatility European engine, QuantLib's deterministic SLV engine,
and the existing Fortran particle calibrator using the same local-volatility
target. This is synthetic validation, not an empirical calibration result.

The synthetic test uses four strikes/sides at each of 91, 182, 274 and 365
days. Maximum absolute backward pricing errors in dollars per share against
the same standalone local-volatility engine:

| Stock/variance correlation | Native 161×161 | Native 241×201 | Native particles | QuantLib 1.44 deterministic |
| ---: | ---: | ---: | ---: | ---: |
| −0.6 | 0.00323 | 0.00133 | 0.01584 | 0.03162 |
| +0.5 | 0.00236 | 0.00137 | 0.01146 | 0.03125 |

The two native resolutions use a base of 120 and 200 time steps, respectively,
plus exact query times. The particle comparison uses 120 steps and 65,536
paths with seed 71. The QuantLib SLV comparison uses its own 151×181
adaptive mesh and interpolates its leverage between calibration steps.
In this setup, supplying intermediate mandatory dates to QuantLib 1.44's
SLV calibrator returned `dates must be sorted unique!`; the benchmark leaves
that list empty and uses exactly the same option expiries in both backward
engines. These results measure errors at the tested resolutions and do not
compare the best attainable errors or establish a speed ranking.
See `benchmarks/heston_slv_fdm.json` for per-option prices, forward-density
pricing errors and marginal diagnostics.
