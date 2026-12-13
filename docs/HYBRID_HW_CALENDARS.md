# Mixed-expiry hybrid Bermudan scenario portfolios

This **qf-equity extension** generalizes [same-expiry scenario P&L](HYBRID_HW_SCENARIOS.md) to
options with different expiries and exercise schedules on one underlying.

```sh
fpm run --profile release hybrid_hw_calendar_demo
fpm test --profile release test_hybrid_hw_calendar
```

Call `hybrid_hw_dated_calendar_scenarios` from `qf_hybrid_hw_bermudan`.
Supply an array of `hybrid_hw_dated_calendar_leg` values, with side, strike,
signed quantity, expiry day and optional exercise days per leg. An
unallocated or empty exercise-day array means European exercise. Each leg
has independently configurable `exercise_before_cash` and
`expiry_before_cash` flags (default: both false). As with the dated
same-expiry API, dates are Gregorian ordinals and year fractions use
ACT/365 Fixed. The curves must have the common valuation day and cover
the longest expiry or allow extrapolation. For fractional input, use
`hybrid_hw_calendar_scenarios` with `hybrid_hw_calendar_leg` values and
an `exercise_schedule` built for each leg, even if the schedule is empty.
The longest leg determines the simulation horizon in both entry points;
the model's original horizon is ignored.

Optional equity shocks change spot and/or initial volatility while
holding long-run variance and the rest of the stochastic model fixed.
Pass `equity_shocks`, one `hybrid_hw_market_shock` per scenario, to the
dated API. For the fractional API set `scenarios(i)%equity_shock`.
The two fields are `spot_pct` (relative percent) and
`initial_vol_points` (percentage points added to `sqrt(v0)`).
Defaults are zero; all fixed cash amounts are unchanged unless
separately overridden.

The first scenario is the baseline. All scenarios share the time grid
formed by the union of exercise dates, expiry dates and cash dates. Each
cash amount column corresponds to one scenario; zero amounts keep their
event node, enabling paired runs when removing or moving a drop. A leg
ignores events after its expiry. An expiry on a cash date uses pre- or
post-drop spot as requested; the other legs' paths and choices are
unaffected by that flag. Use exactly matching fractional times for
coincident events (the dated API does this automatically).

The engine simulates each scenario once under the forward measure of the
longest expiry. A cash flow at time t is multiplied by P(0,Tmax)/P(t,Tmax),
**not** by P(0,T_leg). Consequently short- and long-leg cash flows are
priced in the same units on the same paths. The continuation bound for
a short leg uses the value at the decision date of its own strike bond
P(t,T_leg), multiplied by the common weight. Exercise is refit per leg and
scenario on shared training paths distinct from the held-out pricing paths.

The portfolio P&L and its paired standard error are computed from
scenario-minus-baseline differences of signed portfolio cash flows for
each held-out path. The standard error reflects path sampling conditional
on the fitted policies, not policy-estimation or model uncertainty.
The same result fields and invalid-baseline rules apply as for same-expiry
scenarios. At most 256 legs and 64 scenarios are accepted, subject to
a 4,096-event grid and total work limits. No cross-underlying correlation
or contract-price multipliers are inferred; include a multiplier in
the signed quantity if desired.

Tests compare short- and long-expiry stochastic-rate prices against the
analytic Black–Scholes/Hull–White engine, verify the short-leg bond weight
from the integrated Gaussian rate kernel, and compare paired sampling
errors with closed-form lognormal covariance. Independent Gaussian
quadrature also checks a cash shock with different exercise schedules
and an expiry before the drop.
