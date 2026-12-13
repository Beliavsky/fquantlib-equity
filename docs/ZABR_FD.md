# Two-factor finite-difference ZABR

**Targeted QuantLib 1.44 port:** the diffusion operator, strike-and-forward
concentrating mesh, and Hundsdorfer–Verwer rollback used by
[`ZabrModel::fullFdPrice`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/termstructures/volatility/zabr.cpp).
This is the full two-dimensional PDE, not the one-dimensional local-vol
approximation or the earlier short-maturity formula. It prices European
options on a positive driftless forward, not American equity options.
See [license and attribution](../licenses/quantlib-zabr-fd.txt).

With initial volatility `A0=alpha`, the model is
`dF = A*F**beta*dW`, `dA = nu*alpha**(1-gamma)*A**gamma*dZ`,
with `corr(dW,dZ)=rho`. In normalized coordinates `x=F/F0`,
`y=A/alpha`, the diffusion coefficients are
`alpha*F0**(beta-1)*y*x**beta` and `nu*y**gamma`. The solver
includes the mixed derivative. Five full backward Euler steps with
a checked iterative solve damp the terminal payoff kink, then two
directional implicit sweeps per stage advance the two HV stages.
No C++ or external solver is required.

## Two grid modes

- **Reference grid** (`reference_grid=.true.`): the original QuantLib
  market-unit bounds, one-sided boundary cross terms, default 100 × 100
  nodes and `int(24*T+1)` HV steps. Useful for numerical parity, not
  a recommendation for arbitrary equity price scales. For example, the
  upstream upper forward edge can be below the actual forward on
  sufficiently low strikes of a $100 underlying. The Fortran code
  returns a failure status rather than extrapolating there.
- **Default native grid**, a qf-equity adaptation: dimensionless bounds
  include zero forward and zero volatility. Both zero states absorb;
  the remote upper forward is fixed at intrinsic continuation and
  the remote upper alpha edge reflects. The forward and strike and
  the initial alpha are pinned mesh points. The default is
  161 × 81 nodes, at least 80 HV steps and `domain_sd=6`. Refine the
  node counts and repeat with different `domain_sd` before relying
  on long-dated wing prices. The domain factor is a grid heuristic,
  not a calibrated probability bound.

The positive-volatility PDE is scoped to `0.25 <= gamma <= 1.5`,
`0 <= beta <= 1`, `|rho| < 0.999`, maturities through 10 years, and
strike/forward ratios from 0.05 to 5. Initial Black-equivalent
standard deviation and `nu*sqrt(T)` cannot exceed 1.5; these limits do
not guarantee domain convergence. Zero vol-of-vol takes the analytic
CEV route; otherwise `beta=1` with `rho>0` is rejected on the native
grid rather than imposing ordinary put–call parity in a potentially
strict-local-martingale case. The reference grid keeps the upstream
call convention and the same ordinary parity conversion.

## Run

```text
fpm run --profile release zabr_fd_european < fixtures/zabr_fd_demo.txt
fpm test --profile release test_zabr_fd
```

The pure elemental Fortran API is `qf_zabr_fd::zabr_fd_price`, accepting
a discount factor, a `qf_zabr::zabr_parameters` value, and optional
`forward_nodes`, `vol_nodes`, `time_steps`, `reference_grid` and
`domain_sd`. At a call and put of the same strike the two options
share the mathematical rollback through parity. The current elemental
API solves per requested strike; it is not a shared multi-strike solver.

CLI rows are
`side F K T discount alpha beta nu rho gamma nx ny nt reference domain`.
See [the comparison driver](../tools/check_zabr_fd.py) for details and
[the optional reference C++ driver](../tools/zabr_fd_quantlib.cpp) for
reproduction against QuantLib 1.44. SciPy and QuantLib are not native
build dependencies. Build the reference driver with a QuantLib 1.44 installation, e.g.
`c++ -O2 -std=c++17 tools/zabr_fd_quantlib.cpp -lQuantLib -o zabr_fd_quantlib`.

## What changed in the comparison

- QuantLib 1.44: 51 native reference-grid prices, including gamma 0.75,
  1 and 1.25. Largest difference was 2.55e-7 per 100 units of forward.
  This verifies the port at matched grid settings, not the accuracy of
  the original QuantLib grid as a continuous-PDE solution.
- A separately assembled SciPy sparse matrix exponential gave
  4.49409916 for the test contract on a fixed mesh. Native time error
  fell from 0.004388 at 20 HV steps to 0.0000267 at 320 steps.
  The gamma=1 native result was also checked against the existing
  independent SABR implementation; zero vol-of-vol uses the CEV limit.
- For seven OTM/ATM strikes from $65 to $140 on a $100 forward,
  gamma=1, the worst gap against the short-maturity formula was
  $0.00052 at one week, $0.00058 at one month, $0.01437 at one year,
  and $0.10072 at three years. These are synthetic comparisons with
  a shared parameter set, not a market fit.
- In the three-year gamma=1.25 stress, the $80 put cost $4.7920
  in the short formula and $4.6607–$4.6629 over three finer PDE
  resolutions/domain choices. That roughly 13-cent difference
  survived both space/time refinement and a wider box. Other
  three-year strikes showed greater grid sensitivity; see the
  [raw grid sweep](../benchmarks/zabr_fd.json).

Native verification used Linux; Windows was not tested.
