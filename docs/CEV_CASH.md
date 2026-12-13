# Fixed cash dividends on the equity-spot CEV grid

This is a **qf-equity extension**, not a QuantLib translation. It extends
the [CEV exercise grid](CEV_EXERCISE.md) in the physical equity spot
convention. The driftless grid and analytic CEV APIs are unchanged.

```text
fpm run --profile release cev_cash_demo
fpm test --profile release test_cev_cash
```

Construct a `cash_dividends` object with
`make_cash_dividends(times, amounts, schedule, status)` from `qf_cash`.
Pass `dividends=schedule` to `cev_spot_fd_strip` alongside the strike
strip and common expiry. Times are year fractions from valuation;
amounts are nonnegative cash per share. Dates must be strictly
increasing and not later than expiry. Dates of nonzero drops become time
knots. Contract payoff after a drop is based on
`max(0, spot_before - amount)`. Zero remains absorbing. There is no
automatic strike adjustment.

- **European:** no optional exercise before expiry.
- **Bermudan:** by default a decision coinciding with a drop is made at
  the spot just before the drop. Set `exercise_before_cash=.false.` to
  take that decision at the spot just after. A cash date not listed in
  `exercise_times` is not a decision date by itself.
- **American:** both sides of each drop are available for exercise.
  `exercise_before_cash` has no effect in American mode.
- **Expiry on a nonzero cash date:** specify
  `expiry_before_cash=.true.` to fix terminal payoff at the pre-drop spot,
  or `.false.` to use the post-drop spot. A Bermudan expiry is a single
  terminal payoff at the chosen fixing, not another pre-drop decision
  when fixing is post-drop. American exercise remains available up to it.

Backward propagation uses linear interpolation in spot when stepping
across a drop. Boundaries include future cash events and eligible
exercise opportunities. Sum of cash amounts is limited to 50 times
initial spot (50 in input units if spot is already zero); usual grid
range limits also apply. No-cash/zero-cash results remain unchanged.

The checked-in reference data use an independent Poisson/gamma
transition calculation for beta=0.5. They include one and two
dividends, a high absorption case, and puts and calls exercised before
or after the event. An expiry-drop comparison separately checks the
shifted-strike identities, including the floor-at-zero correction for
puts. In the example chain, the at-the-money Bermudan call is worth about
5.271 before-drop exercise versus 2.667 with after-drop exercise.

Optional fixture regeneration: `python tools/generate_cev_cash_fixture.py`
(with NumPy and SciPy). No Python packages are needed to build or run
the Fortran implementation and tests.
