# Shared finite-difference grids for Heston and Bates strike strips

This is a **qf-equity extension**, not a QuantLib translation. It supports
European, continuously exercisable American, and scheduled-exercise vanilla
options on the Heston and Bates grids. Calls and puts are separate solves.
Within a side all contracts share spot, expiry, exercise convention, model,
carry and any cash-dividend schedule. Strikes may be unsorted or repeated.

Without fixed cash dividends these models are homogeneous in spot and strike:
`V(S,K) = K * u(log(S/K),v0)`. The engine rolls back one strike-normalized
payoff, then evaluates the same solution at each spot-to-strike ratio. The
Greek extractor uses the same spot and variance stencils and exercise checks
as the individual pricers. Delta is `K*u_x/S`; gamma is
`K*(u_xx-u_x)/S**2`. These derivatives hold initial variance and all other
inputs fixed.

## Fixed cash dividends

Pass `dividends=` from `make_cash_dividends` to either strip routine.
Fixed dollar dividends break strike homogeneity: they shift strike-normalized
stock by different amounts. With positive cash dividends the code instead
solves **separate strike payoffs on one physical stock grid**, using
`x=log(S/S0)` with a common scale `S0` equal to valuation spot.
Each strike keeps its own exercise obstacle and boundary values. Matrix
factors, the Bates jump map, and the interpolation weights for each
cash drop are shared within a tile. Tiles cap the memory used for the
live payoff columns. The grid domain is fixed across tiles.

The terminal payoff is averaged across the log-space cell containing its
strike kink, even when the strike is off-grid. Exercise uses the exact
payoff at grid nodes. As in the individual pricers, a scheduled exercise
on the ex-date is post-drop by default; use `exercise_before_cash=.true.`
with `exercise=` for pre-drop. Continuous American exercise can use both
sides of the drop. Dated carry and the diffusion clock still compose with both.

A positive-cash strip saves setup and dividend remapping work, **not**
one time evolution per strike. Do not expect the no-cash speedup. For a
single valid strike the routine uses the individual pricer. A schedule
with no positive amounts retains the original homogeneous method.

## Fortran API

```fortran
use qf_equity, only: dp, qf_call, qf_put
use qf_heston, only: heston_parameters
use qf_heston_fd, only: heston_fd_result, heston_fd_price_strip

real(dp), parameter :: strikes(*) = [85._dp, 95._dp, 100._dp, 105._dp, 115._dp]
type(heston_parameters) :: model
type(heston_fd_result) :: calls(size(strikes)), puts(size(strikes))

model = heston_parameters(.04_dp, 1.6_dp, .045_dp, .48_dp, -.65_dp)
call heston_fd_price_strip(qf_call, 100._dp, strikes, .5_dp, .04_dp, .01_dp, model, calls, american=.true.)
call heston_fd_price_strip(qf_put, 100._dp, strikes, .5_dp, .04_dp, .01_dp, model, puts, american=.true.)
```

`bates_fd_price_strip` in `qf_bates_fd` takes `jumps` immediately before the
result array and also accepts `jump_order=`. Both procedures are `pure`.
They accept `spot_steps=`, `variance_steps=`, `time_steps=`,
`domain_scale=`, `exercise=`, `variance_clock=`, `rate_path=`, and
`yield_path=` as applicable to the single-contract APIs. Do not use
`american=` together with `exercise=`.

Result rows are in input order. Empty arrays are accepted. If result and
strike-array sizes differ, all supplied result rows are invalid. Individual
invalid strikes are excluded before building the domain; they do not affect
other rows. Expiry and the deterministic zero-variance limit do not use a
grid. A failed common grid is reported as a failure rather than silently
launching one solve per strike.

## Resolution and validation

The farthest valid log-moneyness helps determine the shared domain. A wider domain can
reduce resolution at a fixed number of spot steps, so a strip is not
necessarily bitwise identical to a set of narrower individual grids. For a
very wide strike range, refine the spot grid or use more than one strip. Use
the per-row `status` and `greeks_status`: in particular, do not treat a
gamma from a stencil that crosses the exercise boundary as resolved.

```sh
fpm run --profile release --target sv_fd_strip_benchmark
fpm test --profile release --target test_sv_fd_strip
fpm run --profile release --target sv_cash_strip_benchmark
fpm test --profile release --target test_sv_cash_strip
```

The no-cash benchmark prices 50 strikes on both sides, using 100 individual
solves versus two shared solves per model. The cash benchmark instead evolves
100 payoffs on shared grids, with a $6 dividend in one day and another $2
dividend later. Both benchmarks accept `-- --fine`. It reports CPU time, the maximum absolute
price change across all contracts, and Greek differences only where both
methods report smooth estimates. It also counts the excluded Greek comparisons.
The regression test checks against the analytic Heston and Bates pricers,
individual American prices and Greeks, zero jumps, an exercise boundary,
duplicate and invalid strikes, and a scheduled-exercise strip with both
dated carry curves and a diffusion clock.

Example optimized Linux run without cash dividends, 100 contracts per row:

| Grid (spot/variance/time) | Model | Speedup | Max price difference | Max delta difference | Max gamma difference | Greek rows compared |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 128/44/120 | Heston | 53.8x | 0.000263 | 0.000507 | 0.00352 | 97 |
| 128/44/120 | Bates | 53.9x | 0.00171 | 0.000284 | 0.00232 | 97 |
| 256/72/240 | Heston | 51.5x | 0.000072 | 0.000185 | 0.00189 | 99 |
| 256/72/240 | Bates | 50.7x | 0.000352 | 0.000204 | 0.00189 | 98 |

Add `-- --fine` to the benchmark command for the second mesh. These are
differences **between** two discretizations, not error bounds against the
exact model price. In particular, a smooth status is not a guarantee that
a gamma has converged. The timing is machine dependent.

## Cash-dividend benchmark

For 100 American contracts and two dividends, the same optimized Linux
benchmark gave these differences from individual rolls:

| Grid (spot/variance/time) | Model | Speedup | Max price difference | Max delta difference | Max gamma difference |
| --- | --- | ---: | ---: | ---: | ---: |
| 128/44/120 | Heston | 0.99x | 0.0101 | 0.0111 | 0.0227 |
| 128/44/120 | Bates | 0.97x | 0.0136 | 0.0104 | 0.0221 |
| 256/72/240 | Heston | 1.00x | 0.00124 | 0.00256 | 0.0247 |
| 256/72/240 | Bates | 1.04x | 0.00184 | 0.00268 | 0.0200 |

There was no material speedup. Time evolution, not setup, dominates the
work. Prices and delta agreed more closely on the finer grid, but the
largest gamma differences (near the next-day dividend for calls) did
not reliably shrink across the whole chain. Refine spot resolution
before relying on those gammas; a smooth-stencil flag does not detect
every near-dividend sensitivity.

For the two worst fine-grid calls in this run, a targeted check with
256, 448 and 640 stock steps gave shared gammas of
0.15912, 0.16007, 0.16026 (Heston, strike 97.84) and
0.10076, 0.10311, 0.10352 (Bates, strike 99.71). The individual strike-centered
meshes gave 0.13438, 0.15682, 0.16618 and 0.12072, 0.10501, 0.09890
respectively. This shows why neither coarse single-contract gamma should
be treated as an exact reference near this cash event.
