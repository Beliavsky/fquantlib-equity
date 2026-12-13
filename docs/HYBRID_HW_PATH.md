# Three-state Heston–Hull–White paths

**Targeted QuantLib port:** the `BSMHullWhite` branch of
[HybridHestonHullWhiteProcess](https://github.com/lballabio/QuantLib/blob/v1.41/ql/processes/hybridhestonhullwhiteprocess.cpp)
and the associated
[HullWhiteForwardProcess](https://github.com/lballabio/QuantLib/blob/v1.41/ql/processes/hullwhiteprocess.cpp).
This is a frozen-equity-variance time step, not exact joint simulation of
Heston and Hull–White. The explicit grid, counter-based RNG, raw European
strip estimator, and stable zero rate mean-reversion and zero rate
volatility limits are qf-equity additions. See [attribution](../licenses/quantlib-hybrid-hw-path.txt).

`qf_hybrid_hw_path` provides these pure procedures:

- `hybrid_hw_step` is elemental: give it current spot, variance, short rate,
  time, step length, model and three independent standard-normal draws.
- `hybrid_hw_path` returns a reproducible path on an increasing grid
  starting at zero, with a final time no later than the forward-measure date.
- `hybrid_hw_european_strip` evaluates raw terminal puts and calls on the same
  paths, reporting price and sampling standard error. It exists mainly to
  test the path generator; use [conditional Monte Carlo](HESTON_HW_SIGNED_MC.md)
  for lower sampling noise on European correlation comparisons.

The model specifies flat risk-free rate and continuous dividend yield,
Heston parameters, Hull–White parameters, signed stock–rate correlation and
the horizon `T` of the forward measure. Variance–rate correlation is zero.
The squared stock–variance and stock–rate correlations must sum to at most
one to roundoff. The Euler variance state can be negative; diffusion and the
variance drift use its nonnegative part, as in the source. Keep the signed
variance state for the following step. No cash dividends, early exercise,
or dated curves are wired to this process in this release.

**Discounting:** each state carries the normalized inverse numeraire
`P(0,T)/P(t,T)`. It is one initially and equals the initial expiry discount
factor at `T`. It is not a pathwise money-market discount factor. Under the
`T`-forward measure it weights a cash flow due at that state's time, including
a time before `T`.

## Verification

- 72 fixed-shock cases compare with the pinned QuantLib equations and its
  bound rate-process and bond-model routines. `tools/generate_hybrid_hw_step_fixture.py`
  regenerates these cases using QuantLib 1.41. The Python package does not
  expose the hybrid process class itself.
- Independent tests cover correlated Black–Scholes/Hull–White limits and
  intermediate numeraire checks for a unit bond and prepaid stock.
- In a stochastic-variance 10-year test, 18 mixed-right prices over three
  strikes and stock–rate correlations −0.60, 0 and +0.60 matched the
  variance-conditioned reference within 0.35 combined sampling standard
  errors at 256 path steps. That is a sampling comparison, not a bound
  on discretization error. Both numerical estimators use time stepping.

```sh
fpm run --profile release hybrid_hw_path_demo
fpm test --profile release test_hybrid_hw_path
```
