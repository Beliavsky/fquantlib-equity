# Mix analytic and simulated pricing in a CSV portfolio

`--mixed` is a **qf-equity extension** to the
[scenario CSV runner](HYBRID_HW_SCENARIO_CSV.md). It reuses the
QuantLib-derived European pricers and the existing Monte Carlo engine.
Use at most one of `--mixed`, `--european-cv`, `--greeks=…`, or the benchmark flags.

- **`bsm_hw`**: the portfolio model reduces to constant-volatility
  Black–Scholes/Hull–White in every scenario, after applying the shocks.
- **`heston_hw`**: otherwise, use analytic Heston–Hull–White when stock–rate
  correlation is zero, or the rate shock is absent. The engine retains
  stochastic or mean-reverting equity variance. It never silently freezes it.
- **`monte_carlo`**: simulate legs that are not eligible analytically, including
  early exercise, cash dividends affecting the payoff, and stochastic
  stock–rate correlation outside the exact BSM case.

A leg is routed analytically only if it prices that way in BASE and **every**
requested scenario. For example, a cash dividend introduced in one scenario
before a European payoff routes that leg to simulation in all scenarios.
A payoff fixed before the expiry-day dividend remains eligible. A model can
be exact BSM in the baseline but not after an initial-volatility shock when
mean reversion is present. In that case use the exact Heston engine if eligible,
or simulate. The `engine` column names the route; TOTAL reports `mixed` when
the routes differ. Routing does not change the behavior of existing flags.

The simulated legs share training and pricing paths with one another as
before. Analytic legs do not enter the Monte Carlo grid or training. Analytic
values are added to the signed portfolio before reporting value and P&L.
Sampling errors come from the **sum of signed simulated legs on each path**
and, for paired P&L, the scenario-minus-BASE change on those same paths.
An analytic leg adds no sampling noise. This does not guarantee a narrower
error bar: simulating a European hedge on the same paths can offset the
sampling noise of a Bermudan. Omit the flag to compare with full Monte Carlo.
Error bars do not capture model error, time-step bias, or separate uncertainty
from fitting the exercise policy. An all-analytic portfolio reports zero
sampling error.

An incomplete portfolio still produces CSV and exits with code 2. Analytic
legs that priced remain visible if the simulated part fails. P&L for the
whole portfolio requires a priced BASE and scenario.

## Example

From the project root (one line):

```text
fpm run --profile release hybrid_hw_scenario_csv -- fixtures/hybrid_mixed_csv/positions.csv fixtures/hybrid_mixed_csv/scenarios.csv fixtures/hybrid_mixed_csv/model.csv fixtures/hybrid_mixed_csv/exercise.csv --mixed
```

The book is long a one-exercise-date Bermudan put and short the matched
European put. The stress lowers spot from 100 to 94. An independent calculation
with the exact exercise policy gives P&L of about +0.06385 per share.
The supplied sample's Monte Carlo uses a fitted exercise policy, so its
estimate need not equal that number exactly.

The pure Fortran entry point is `hybrid_hw_dated_calendar_mixed` in
`qf_hybrid_hw_bermudan`. It fills the existing scenario result type and returns
one engine code per position, fixed across scenarios.
