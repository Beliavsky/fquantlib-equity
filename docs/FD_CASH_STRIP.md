# Batched finite differences for cash-dividend strips

**qf-equity extension, not a QuantLib port.** Mixed calls and puts
share a concentrated stock grid, time grid, preassembled
finite-difference coefficients, and cash-jump interpolation weights.
Each American option retains its own obstacle and policy iteration.
The preceding time step's exercise policy is a warm start, not an
exercise decision carried over from another strike. Every step must
pass a complementarity residual check. The policy is reinitialized
after cash jumps. Before each jump, American holders can still exercise;
continuation is interpolated at the post-dividend stock price.

## Use

```sh
fpm run american_fd_cash_strip -- 110 .0767123287671233 .05 0 .25 1024 2048 fixtures/example_fd_strip_cash.csv fixtures/example_qdfp_strip.csv
```

Arguments are spot, maturity in years, risk-free rate, continuous
dividend yield, volatility, even space-step count, time-step count,
cash CSV and strike CSV. The cash header is `years,cash`, with dates
strictly increasing and inside the life of the option; a header alone
means no cash dividends. The strike header is `id,side,strike` with C
or P for side. The CLI returns price, delta and gamma without reordering.

The pure Fortran API is:

```fortran
use qf_fd_strip, only: finite_difference_strip
! side(:) contains qf_call or qf_put; div is a cash_dividends object.
results = finite_difference_strip(side, spot, strikes, years, rate, yield, vol, &
    1024, 2048, dividends=div)
```

The result is an array of `fd_result` records. An optional
`american=.false.` makes the entire strip European. Unsorted strikes,
duplicates and empty strips are supported. Invalid contract rows are
isolated; a bad common input invalidates the strip. A shape mismatch
returns invalid statuses for all strikes. The working policy and value
buffers are tiled in blocks of 64 contracts, and assembly is shared
within a block. The spot grid spans the valid strikes; a very wide
strip may benefit from splitting nearer and farther strikes into
separate batches for resolution. Use finer grids to check prices and
especially Greeks near payoff or exercise kinks.

All strikes share one spot, expiry, flat rate, continuous yield, and
cash schedule. Supply a scalar volatility for the original common-vol
path or a volatility array for the [strike-specific extension](FD_SMILE_STRIP.md).
This interface does not yet handle term curves, explicit Bermudan
schedules, variance clocks, or IV inversion. The existing scalar APIs and
default model are unchanged.

## Verification and timing

Three synthetic markets (36 mixed contracts) include a dividend one
day away, multiple payments, consecutive cash dates, and a negative
rate. At 1024 space × 2048 nominal time steps, the largest price
difference was **3.63e-5** against the scalar concentrated solver and
**7.90e-4** against independent
[QuantLib 1.41 Spot-model FD](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdblackscholesvanillaengine.cpp)
prices. A one-strike strip uses the same mesh as the concentrated
scalar solver. The largest observed price/delta/gamma difference in
those controls was 1.94e-13. In the one-day-before-ex-dividend market,
the deepest tested call gained **$2.62** per share from the exercise
right relative to the otherwise identical European valuation.

```sh
fpm run fd_cash_strip_benchmark --profile release
```

The timing benchmark uses two cash-dividend markets and 384 × 576
nominal steps. Representative Linux runs were around **1.25–1.33× as
fast** as individual concentrated solves with the same nominal step
counts. The wider shared mesh is not identical to each scalar mesh;
the worst price difference at these coarser timing settings was
about **0.00041** per share. This is a smaller gain than the fixed-point
strip: separate American exercise solves still dominate runtime.

Regenerate the reference using the Python bindings for QuantLib
1.41, and rerun the CLI check:

```sh
python tools/generate_fd_cash_strip_fixture.py fixtures/fd_cash_strips_quantlib_141.csv
python tools/test_american_fd_cash_strip.py --profile release
```

The Fortran library and tests use the included fixture and do not
require Python or QuantLib to build.
