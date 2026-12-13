# Cash-dividend strips with one volatility per contract

**qf-equity extension, not a QuantLib port.** The finite-difference
strip accepts either a scalar volatility or one volatility per row.
Each contract uses its supplied constant volatility for the full
life of that contract; the input does not describe a local-volatility
or stochastic-volatility model.

The mesh, event times, and cash interpolation are shared. Diffusion
coefficients are shared only for exactly equal volatilities within a
working tile. No averaging or rounding of volatility is used. Each
contract still solves its own American exercise problem, without
inferring its decisions from another strike. The spatial envelope is
chosen using the valid diffusive contracts, including the widest
dispersion; when a low-volatility row sits beside a much higher one,
check spatial and temporal convergence or split the strip. Zero-volatility
contracts use the deterministic payoff path and do not require diffusion.
Negative/nonfinite volatility and numerically unusable standard deviations
are diagnosed per row without poisoning the other entries.

## Interface

```fortran
use qf_fd_strip, only: finite_difference_strip
! side, strikes, vols are conformable rank-one arrays.
results = finite_difference_strip(side, spot, strikes, maturity, rate, yield, vols, &
    2048, 4096, dividends=div)
```

A length mismatch returns invalid statuses. The common-volatility API,
CSV form and pricing defaults are unchanged. To supply a volatility
per CSV row, use `row` and an `id,side,strike,vol` header:

```sh
fpm run american_fd_cash_strip -- 100 .5 .05 0 row 2048 4096 fixtures/example_fd_smile_cash.csv fixtures/example_fd_smile_strikes.csv
```

The cash dates are year fractions, not calendar dates. The example
has spot 100, a single cash payment of 5 at year fraction 0.25,
expiry 0.5, a flat 5% rate, and zero proportional dividend yield.

## Independent checks

For these calls, positive rates and zero proportional yield make
immediate pre-dividend exercise the only early decision worth
considering. At the jump use the greater of intrinsic value at
the pre-jump spot and the European continuation value at the
post-jump spot. Integrating this maximum over the pre-jump
lognormal distribution gives a price without a finite-difference mesh.

- On five call contracts (volatilities 10% to 80%), the maximum
  difference from that price fell from **0.00247** on a 512×1024
  grid to **0.000762** on a 2048×4096 grid, in dollars per share.
- The corresponding European check was within **0.000654** of the
  no-early-exercise integral. The refined American batch and scalar
  solver agreed within **0.000070**.
- At pre-dividend spot 103, the 90-strike call at 80% volatility
  waits (continuation 19.8042 vs. exercise 13), while the 100-strike
  call at 10% exercises (continuation 1.6065 vs. exercise 3).
  The batch reproduces this reversal just before the jump.
- The put reversal is separate, with no cash dividends: at spot 100
  the 105-strike zero-volatility put exercises for 5; the 110-strike put
  at 80% volatility has a **European** lower bound of about 26.8967,
  already above the immediate payoff of 10. Strike monotonicity of
  exercise decisions does not extend to different volatility inputs.

## Timing

```sh
fpm run fd_smile_strip_benchmark --profile release
```

The benchmark compares 64 mixed cash-dividend contracts with 384×576
nominal steps. In two Linux runs the speedups vs. individual solves
were **1.31–1.36×** with one volatility, **1.27–1.35×** with four repeated
values, and **1.22–1.37×** with all values distinct. Policy work varies
by scenario, so these timings do not establish a ranking by number
of distinct volatilities. The largest same-step
price difference across these modes was **0.00159** per share. Timing
uses equal nominal dimensions, not equal realized price-error bounds,
because the common mesh and scalar meshes differ. The much wider
10%–80% spread above is a separate refinement test.

The Python scripts regenerate the independent values and test the CSV
entry point:

```sh
python tools/generate_fd_smile_integrals.py fixtures/fd_smile_integrals.csv
python tools/test_fd_smile_strip_cli.py --profile release
```

Only reference generation requires SciPy. The Fortran package uses the
included results, with no Python or QuantLib requirement.
