# Three-factor Heston–Hull–White finite differences

**Targeted QuantLib 1.44 port** of the
[Heston–Hull–White operator](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/operators/fdmhestonhullwhiteop.cpp)
and [Hundsdorfer–Verwer splitting](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/schemes/hundsdorferscheme.cpp)
used by `FdHestonHullWhiteVanillaEngine`. The native mesh, boundary stencil,
terminal payoff smoothing, and interpolation are not copies of QuantLib's.
There is no pricing dependency on C++, Python, or QuantLib.

The state is stock S, variance v, and the centered short-rate factor z.
With flat initial rate r0, the short rate is `r0 + 0.5*(rate_vol*B(t))**2 + z`,
where `B(t) = (1-exp(-a*t))/a` and z is an Ornstein–Uhlenbeck process
with mean reversion a and diffusion rate_vol. The stock–variance and stock–rate
mixed derivatives are both included. The variance and rate shocks are
uncorrelated, so the input correlations must satisfy
`model%rho**2 + rho_sr**2 <= 1`.
Discounting is included in the rate direction of each backward step.

## Use

```text
fpm run --profile release heston_hw_fd_demo
fpm test --profile release test_heston_hw_fd
```

`qf_heston_hw_fd` exports the pure elemental scalar `heston_hw_fd_price`
and pure `heston_hw_fd_price_strip`. The strip solves one grid for multiple
strikes with the same expiry, side, and exercise schedule via strike
homogeneity; price calls and puts with separate strip calls. Model parameters
use the existing `heston_parameters(v0,kappa,theta,sigma,rho)` and
`heston_hw_rate_parameters(mean_reversion,rate_vol)` types. For the year-fraction entry points, the fallback initial
rate and continuous dividend yield are flat and continuously compounded.
[Supply dated curves](HESTON_HW_FD_CURVES.md) for non-flat carry.

- Without exercise arguments, prices are European.
- Pass `exercise=schedule` using `make_exercise_schedule` with times in years
  from valuation and strictly before expiry. At each date the grid takes the
  larger of intrinsic and continuation. Dates are hit exactly, including a
  decision at valuation if scheduled. An empty schedule is exactly European.
- Set `american=.true.` to project at each backward time step. This is a
  time-grid approximation to continuous exercise, not an exact exercise
  boundary solver. Refine time and space for sensitive contracts.
- Defaults are 129 stock, 37 variance, 25 rate nodes, and 100 time steps
  before splitting at exercise dates. Stock and rate node counts must be odd.
  The returned result carries actual time and exercise steps plus status.
- The solver does not extrapolate a strike outside the interior stock grid.
  Unsupported inputs and failed solves return NaN with status. See the
  [cash-dividend extension](HESTON_HW_FD_CASH.md).
  Set `greeks=.true.` for [same-grid delta, gamma, and initial-volatility vega](HESTON_HW_FD_GREEKS.md).

The grid is concentrated in log-moneyness and variance near zero. The
stock stencils take derivatives in S on that grid so a payoff linear in
stock is represented accurately. At drift-dominated interior nodes the
directional discretization uses an upwind stencil. Payoff averaging is
restricted to the kink at expiry; exercise uses the raw payoff.

## Verification

The native tests check European prices against Fourier Heston–Hull–White
at zero stock–rate correlation, the Black–Scholes–Hull–White limit at constant
variance, the Heston limit at zero rate volatility, put–call parity, refinement,
signed correlations, and European/Bermudan/American ordering.

For the optional QuantLib comparison, build and link
`tools/verify_heston_hw_fd_grid.f90` against the FPM library, then run
`python tools/compare_quantlib_heston_hw_fd.py path-to-executable`
with QuantLib 1.44 installed. It compares different meshes and separately
reports European, Bermudan, and American errors. The synthetic panel and
its results do not establish market fit or accuracy for every parameter set.

In the demo, a one-year ATM put with stock–rate correlation -0.40 is
$7.0480 European, $7.2708 with three quarterly exercise opportunities
before maturity, and $7.3397 with exercise on every time step.

On the recorded panel, the maximum price differences from QuantLib 1.44
were $0.00155 across 24 Europeans, $0.00210 across six Bermudans, and $0.00274
across three American puts. The European panel includes both signs of
stock–rate correlation. See `benchmarks/heston_hw_fd_quantlib_1_44.json`.
