# European and American Heston finite differences

`qf_heston_fd:heston_fd_price` computes European and American calls and
puts under Heston stochastic variance, flat continuously compounded
rates, and a flat continuous dividend yield. It is a **targeted port**
of the [QuantLib Hundsdorfer–Verwer predictor/corrector stages](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/schemes/hundsdorferscheme.cpp),
not the entire [QuantLib Heston vanilla engine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdhestonvanillaengine.cpp).
The mesh, spatial stencils, boundary conditions, and interpolation are
qf-equity implementations. See `licenses/quantlib-heston-fd.txt`.

```fortran
use qf_equity, only: dp, qf_put
use qf_heston, only: heston_parameters
use qf_heston_fd, only: heston_fd_price, heston_fd_result
type(heston_parameters) :: diffusion
type(heston_fd_result) :: price
diffusion = heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
price = heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.01_dp,diffusion,american=.true.)
```

The function is pure elemental. The optional
`spot_steps,variance_steps,time_steps` give the number of intervals
(defaults 192, 64, 240). The spot count must be even. `domain_scale`
between 1 and 2 enlarges both spatial domains for tail checks.
The result reports price, status, actual step counts and the grid
bounds. Zero maturity returns intrinsic value with `qf_expired`.
Absorbing zero variance is handled by deterministic optimization
instead of discretization.

The solver works in log spot relative to the strike and instantaneous
variance. Both grids concentrate near the relevant low-variance/strike
region. The two directional operators are solved implicitly, with
prefactored tridiagonal systems. Correlation enters through a mixed
derivative in the explicit part of the splitting scheme. At zero
variance the PDE retains the drift toward positive variance; the
upper variance closure is an approximation checked by enlarging the
domain. The strike kink uses one cell-average value at expiry.
For American exercise the value is projected onto the payoff after
every full step. This is an exercise-time discretization of continuous
early exercise, not a market-calendar exercise schedule or an exact
solution of the continuous obstacle problem at finite resolution.

### Scope and convergence

Use the existing analytic Heston pricer for European options when
there is no reason to use a mesh. Refine the spot, variance, and time
grids and check domain size for tight American tolerances, particularly
with very low initial variance, near-expiry options, large vol of vol,
or strong correlation. Returned prices are grid approximations,
not certified error bounds. The Feller condition is not required.
This solver supports `T <= 10` years, `abs(log(S/K)) <= 3`,
`abs(r),abs(q) <= .5`, `v0,theta <= 2`, `kappa <= 20`, and
`sigma <= 3`; perfect correlation is not supported. It does not
yet handle jumps or dated curves. For Bermudan
exercise see the [schedule guide](STOCHASTIC_VOL_EXERCISE.md). For discrete dividends,
see the [cash schedule guide](HESTON_CASH_DIVIDENDS.md).
Existing pricers and default choices are unchanged.

### Verification

The optional comparison spans 48 European and 48 American prices,
with 45-day and one-year expiries, moneyness on both sides of the
strike, both correlation signs, and parameters on both sides of the
Feller condition. In price units with spot 100:

| Spot / variance / time intervals | European max / RMS error | American max / RMS error |
| --- | ---: | ---: |
| 128 / 48 / 120 | 0.01913 / 0.00447 | 0.01763 / 0.00431 |
| 256 / 88 / 240 | 0.00616 / 0.00142 | 0.00404 / 0.00094 |

European references are QuantLib's analytic Heston engine. American
references are QuantLib's 240-time, 300-spot, 120-variance-point FD
engine with two damping steps. Changing the QuantLib grid from
120 / 180 / 80 (time / spot / variance) changed its own American
prices by up to 0.00684, so the errors above are differences between
numerical engines, not certified distances from the exact prices.

The native tests include pinned reference prices, put–call parity,
the constant-variance limit against the existing one-dimensional
FD solver, starting variance zero, spatial refinement, enlarged
domains, and an American call with no dividends and positive rates
(which should agree with its European equivalent).

### Run and verify

```sh
fpm run --profile release --target heston_fd_vanilla < fixtures/heston_fd_inputs.txt
fpm test --target test_heston_fd
```

The input file has one option per line, with `side` 1 (call) or -1
(put), an exercise flag 0 (European) or 1 (American), and the grid
counts at the end. Run the optional independent comparison with
QuantLib-Python 1.41 using `python tools/compare_quantlib_heston_fd.py --jobs 6`.
