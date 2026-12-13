# Price a mixed-expiry portfolio from CSV

`hybrid_hw_scenario_csv` is a **qf-equity extension**. It runs the
[Heston/Hull–White scenario engine](HYBRID_HW_CALENDARS.md) on one
underlying, with European and Bermudan legs that can have different
expiries. No Python or source editing is needed to run it.

From the package directory, run this as one line:

```text
fpm run --profile release hybrid_hw_scenario_csv -- fixtures/hybrid_scenario_csv/positions.csv fixtures/hybrid_scenario_csv/scenarios.csv fixtures/hybrid_scenario_csv/model.csv fixtures/hybrid_scenario_csv/exercise.csv fixtures/hybrid_scenario_csv/curves.csv fixtures/hybrid_scenario_csv/dividends.csv > pnl.csv
```

Use quotes around paths containing spaces. The first three files are
required. The last three can be omitted from the end of the command,
or replaced with `-` when supplying a later optional file.

## Input headers

- **Positions:** `id,side,strike,expiry,quantity,multiplier,exercise_cash,expiry_cash`.
  Side is `C` or `P`. Quantity is signed and multiplier is positive.
  The two cash columns take `PRE` or `POST`, relative to any drop on the
  exercise date and expiry date, respectively. `TOTAL` is reserved.
- **Scenarios:** `id,rate_bp,yield_bp`. Each row applies a parallel shift in
  continuously compounded rate and continuous dividend yield; 100 bp =
  1 percentage point. `BASE` is implicit and always reported first.
  Use zero shifts for a cash-only shock or an explicit curve replacement.
  For equity shocks, use `id,rate_bp,yield_bp,spot_pct,initial_vol_points`
  and supply both extra numeric fields for every row. The old three-field
  format still works unchanged. A file containing only either header runs
  just the baseline. See `fixtures/hybrid_scenario_csv/scenarios_equity.csv`
  for a combined shock example.
- **Model:** `valuation,spot,rate,yield,v0,kappa,theta,vol_of_vol,rho_sv,hw_a,hw_vol,rho_sr,training,pricing,steps,seed`.
  Supply exactly one row. Rate and yield are flat continuously compounded
  decimal rates (e.g., 0.05), used if no dated curve is provided.
  Heston's `v0` and `theta` are **variances**, not volatilities;
  `rho_sv` and `rho_sr` are stock–variance and stock–rate correlations.
  The variance–rate correlation is zero. `training` counts separate
  paths used to fit exercise policies, `pricing` counts held-out paths,
  and `steps` sets the approximate time mesh. At least 32 training
  paths are necessary for scheduled exercise. Choose a larger count
  and check price stability for actual use.
- **Exercise:** `id,date`. Each row is an exercise opportunity for an existing
  position. Dates must strictly increase within each ID, on or after
  valuation and before expiry. An ID with no rows has European exercise.
- **Curves:** `scenario,kind,date,discount_factor`. Kind is `rate` or `yield`.
  Supply strictly increasing dates for each scenario/kind, after valuation
  through at least the longest expiry. The valuation factor is implicitly 1;
  there is no extrapolation. A scenario/kind with rows replaces the entire
  corresponding baseline curve; no rows means inherit baseline (or use the
  flat model rate if none). The parallel shock, if nonzero, also applies to
  a replacement: factor × exp(−bp × 0.0001 × ACT/365F years).
- **Dividends:** `scenario,ex_date,amount`. Amount is a nonnegative cash
  payment per share. An omitted scenario/date inherits `BASE` for that date,
  or zero if the baseline has no row. An explicit zero removes a baseline
  payment while retaining the same simulation grid. A date move uses two
  rows: zero at the old date and a positive amount at the new one.
  Dates may appear in any order; duplicate scenario/date pairs are rejected.

Dates are `YYYY-MM-DD`. Data is unquoted, commas separate fields, and IDs
use letters, digits, periods, underscores and hyphens. IDs are case-sensitive.
UTF-8 BOM and Windows CRLF are accepted. Headers must match those above;
blank data lines are ignored.

## Spot and initial-volatility shocks

- `spot_pct=5` maps the baseline spot to 1.05 times spot. Fixed cash
  amounts do not scale with spot unless the scenario explicitly changes
  them in the dividends file.
- `initial_vol_points=5` adds 0.05 to the model's **initial volatility**
  `sqrt(v0)`, then squares to get stressed initial variance. For example,
  `v0=0.0625` (25% initial volatility) becomes `v0=0.09` (30%).
  The long-run variance `theta`, mean reversion and volatility of
  volatility do not change. A stressed initial volatility of zero is
  valid; a negative one, or a nonpositive shocked spot, is rejected.
- Equity shocks can be combined with any carry or cash shock. Each
  scenario refits exercise, including any valuation-day exercise.
  The draws and event grid remain shared; portfolio error bars include
  the correlations between the stressed and baseline cash flows.

For paired delta and initial-volatility vega instead of a scenario table,
append `--greeks=1,1` (or your desired bump sizes). See
[portfolio Greeks](HYBRID_HW_PORTFOLIO_GREEKS.md) for units, error bars
and interpretation of the full- and half-bump results.

For eligible European legs use `--bsm-hw=compare` to add an analytic
price reference alongside Monte Carlo, or `--bsm-hw=only` to skip
simulation. See the [analytic benchmark guide](HYBRID_HW_BSM_BENCHMARK.md)
for eligibility rules and model labels. To retain stochastic equity variance
with independent rate shocks, use `--heston-hw=compare` or
`--heston-hw=only`; see the [Heston benchmark guide](HYBRID_HW_HESTON_BENCHMARK.md).

Use [`--mixed`](HYBRID_HW_MIXED_CSV.md) to route eligible legs to exact
analytics and simulate the rest in one run.

Use [`--european-cv`](HYBRID_HW_EUROPEAN_CV.md) to reduce sampling
noise with a matched European payoff on the same paths.
Use [`--stopping-cv`](HYBRID_HW_STOPPING_CV.md) instead to condition that
control at each path's chosen exercise date.

## Output and diagnostics

The output contains one row per position plus `TOTAL` for each scenario.
`unit_price` is per share. `position_value` and `pnl` include signed
quantity and multiplier. `portfolio_se` and `paired_pnl_se` are reported
on total rows only; paired error uses **scenario-minus-base portfolio
cash flows on each common path**, not independent leg errors.
`early_exercise_fraction` is the fraction of held-out paths exercising
before expiry. It is not a probability forecast.

Bad input exits nonzero with a file-and-line diagnostic on stderr.
If an otherwise valid request cannot price a scenario (e.g., incomplete
curve coverage), the CSV includes its failure status, leaves missing
numbers empty, still reports valid scenarios, and exits nonzero. A
failed baseline leaves P&L fields blank even where absolute value is
available. This is a numerical modelling tool, not a market data feed.

Optional developer cross-check (Python standard library only):
`python tools/test_hybrid_hw_scenario_csv.py CSV_EXECUTABLE DEMO_EXECUTABLE`,
where the second executable is `hybrid_hw_calendar_demo` from the same
build. It checks fixture parity, Windows line endings, cash removal,
scenario failure isolation, equity shocks versus a directly rebased model,
and malformed input.
