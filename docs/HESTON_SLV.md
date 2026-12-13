# Heston stochastic local volatility with supplied leverage

This **targeted QuantLib port** adapts the leverage terms of
[`FdmHestonOp`](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/operators/fdmhestonop.cpp)
to the existing native two-dimensional Heston finite-difference solver.
It prices European and scheduled Bermudan calls or puts with flat
deterministic rates and continuous yields.

The stock volatility is `L(t,S)*sqrt(V)`. In log-spot, equity variance
and its drift correction scale with **L²**, while the mixed spot/variance
term scales with **L**. The CIR variance process itself is unchanged.
The leverage table is an input, not implied volatility or a calibrated
local-volatility surface. Calibration, QuantLib's variance mixing factor,
cash dividends, and stochastic rates are not included by these entry points.

```sh
fpm run --profile release heston_slv_strip -- fixtures/heston_slv_strip.txt
```

Input records:

1. `N NT NS NE NX NV NSTEPS`: contracts, leverage times, leverage spots,
   exercise times, and grid resolutions.
2. `SPOT T R Q V0 KAPPA THETA SIGMA RHO`.
3. `NT` times in years from valuation, then `NS` absolute spots on the next line.
4. `NT` leverage rows, with `NS` positive factors on each row.
5. If `NE>0`, one line of exercise times in years from valuation. Expiry
   exercise is implicit. Omit this line when `NE=0`.
6. One `C strike` or `P strike` per contract; outputs preserve input order.

In Fortran, use `qf_heston_leverage:make_heston_leverage` with
`values(time_index,spot_index)` and call
`qf_heston_fd:heston_slv_fd_price` (pure elemental) or
`heston_slv_fd_price_strip` (pure). Check `valid_heston_leverage` on
the constructed table. Axis entries must be strictly increasing
(singletons are allowed); input factors must be in [0.01,3].
Interpolation is bilinear, with explicit constant extrapolation along
both axes. Time is sampled at each rollback step's calendar midpoint.
An all-one table delegates directly to the existing Heston pricer.
Otherwise each strike has its own payoff on a common absolute-spot
mesh. Sampling one strike-normalized solution at shifted spots would
give the wrong leverage at those spots.

For very wide or high-leverage domains, refine the grid and check the
price before interpreting Greeks. Existing entry points for ordinary
Heston and Bates continue to use their existing behavior.

## Checks

```sh
python tools/check_heston_slv.py PATH_TO_HESTON_SLV_STRIP
```

This checks European and Bermudan strips against QuantLib 1.41 and
tests European put-call parity. Native focused tests also verify unit
leverage equality, constant leverage equivalent to rescaling the
Heston variance process, the analytic time-dependent Black limit
when variance is deterministic and leverage depends only on time,
and invariance to strip ordering.

On the synthetic spot-100 benchmark, the maximum native/QuantLib gap
was 0.00551 across 24 prices. The two-date Bermudan panels use both
positive and negative stock/variance correlation. The largest numerical
European put-call parity gap was 0.00524. These are finite-grid
comparisons, not accuracy guarantees for arbitrary leverage tables.
