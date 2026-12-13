# TR-BDF2 for Black–Scholes cash-dividend strips

**Targeted QuantLib port:** the two-stage TR-BDF2 time integrator from
[QuantLib 1.44](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/schemes/trbdf2scheme.hpp).
The port uses the existing qf-equity concentrated log-spot grid, local
generator, payoff, cash-dividend remap, and American policy iteration.
This is not a new model. QuantLib applies its American step condition
after a complete step; this implementation solves the American obstacle
at both implicit stages, reusing the shared policy solver. See
[license/attribution](../licenses/quantlib-trbdf2.txt).

## Scheme

For a step of length h in backward PDE time, first use a trapezoidal
step of length alpha*h, with alpha = 2 − sqrt(2). Use the result Y to
form the second-stage right-hand side:

```text
rhs = (Y - (1-alpha)^2 * U_old) / (alpha * (2-alpha))
(I - beta*h*A) U_new = rhs,       beta = (1-alpha)/(2-alpha)
```

For this alpha, beta = alpha/2, so both stages have the same implicit
matrix. Boundary values are evaluated at the stage's actual time.
The American variant solves the corresponding obstacle problems rather
than clipping an unconstrained solution afterwards. Both schemes
retain the existing two implicit half steps at expiry and after each
cash remap (Rannacher damping). TR-BDF2 does not use the old adaptive
Crank–Nicolson theta blend; `extra_implicit` still only reports that
blend. Fixed cash events are kept on their own exact time boundary:
stock changes to `max(S - D, 0)` and American exercise can occur just
before a cash drop. Purely European exercise uses the same event remap.
The method has second-order time accuracy in the smooth linear problem;
exercise boundaries and dividend jumps can change observed convergence.

## Use

`qf_fd_strip:finite_difference_strip(..., time_scheme=fd_trbdf2)`,
where `fd_trbdf2` and `fd_damped_cn` are exported from `qf_fd_strip`.
It works for a shared volatility or a volatility per strike. Omit
`time_scheme` for exactly the existing default. Scope is the **shared
flat-rate Black–Scholes strip** with optional cash dividends and American
or European exercise; no change to the separate scalar, dated-curve,
Bermudan, stochastic-volatility, or local-volatility solvers.

Use the existing `american_fd_cash_strip` CLI with its usual arguments
plus `--scheme=trbdf2`. `--scheme=cn` explicitly selects the unchanged
default. Or run the included comparison:

```sh
fpm run --profile release fd_trbdf2_benchmark < fixtures/trbdf2_demo.txt
fpm test --profile release test_fd_trbdf2
python tools/check_trbdf2.py /path/to/fd_trbdf2_benchmark
```

The benchmark reads header
`count NX NT reps scheme american cash_count spot years rate yield volatility`,
followed by cash rows `time amount` and option rows `side strike`.
Scheme 0 = damped adaptive-theta CN and 1 = damped TR-BDF2.
The benchmark times complete native strips, including setup
and cash remapping, excluding I/O. Python reference tools use SciPy
and QuantLib 1.44, neither of which is required for the native build.

## Verification and matched-grid results

For six European contracts on a fixed spatial grid, an independent sparse
matrix exponential provides a time-continuous semidiscrete benchmark.
The last two TR-BDF2 refinements gave observed price-error order 1.995.
Twelve fine-grid American calls/puts with discrete cash matched QuantLib
1.44 within $4.6e−5/share in price and 1.23e−6 in gamma on the tested
cases. Grid and American exercise treatment differ, so this is not a
same-grid equality test.

Each Linux benchmark uses 42 American call/put prices on the **same
384-interval spatial grid**, compared with a fine time solve on that grid.
The first sustained tested grid must meet **both** max price error
$0.003/share and max gamma error 0.0005 across every quote. The fine
reference was checked against refined TR-BDF2 on the same spatial grid.
These are time-discretization budgets, not limits on total spatial
or model error.

| Cash dividend panel | CN steps / ms | TR-BDF2 steps / ms | CPU speedup |
| --- | ---: | ---: | ---: |
| 7d, $1.50 cash on day 2 | 512 / 103.9 | 32 / 30.3 | 3.42× |
| 30d, two cash events | 256 / 55.6 | 32 / 29.2 | 1.90× |
| 2d, $0.60 cash at half-day | 512 / 90.3 | 32 / 28.1 | 3.22× |

The old default's adaptive blend moves toward backward Euler on
coarser steps; this is the actual application baseline, not an
undamped, pure CN comparison. Each TR-BDF2 macro step has two solves;
the timing includes both. For 30 days with two cash payments, about
29 ms on each method (32 TR-BDF2 vs 64 old steps) gave max gamma errors
0.00015 vs 0.00183. Full timing sweeps and references:
[benchmarks/trbdf2.json](../benchmarks/trbdf2.json). Windows untested.
