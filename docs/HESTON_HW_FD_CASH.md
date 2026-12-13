# Cash dividends in three-factor Heston–Hull–White finite differences

The cash jump is a **targeted adaptation of QuantLib's cash step**, with a
corrected three-axis remap. Explicit before/after exercise and expiry are
**qf-equity extensions**, consistent with the existing three-factor
Monte Carlo pricer.

```text
fpm run --profile release heston_hw_fd_cash_demo
fpm test --profile release test_heston_hw_fd_cash
```

Pass a schedule from `qf_cash::make_cash_dividends` as `dividends=` to the
scalar or strip pricer. The amounts are in the same currency units as
spot and strike, not percentages. Dates must be strictly increasing;
combine amounts that fall on the same date before creating the schedule.
Valuation-date and post-expiry cash are not accepted. Zero dividends are
ignored. The scalar and strip APIs accept [dated carry curves](HESTON_HW_FD_CURVES.md) or
flat carry.

At a pre-expiry ex-date, stock drops to `max(S - D, 0)`; variance and the
short-rate factor are unchanged. If the date is also an exercise decision:

- `exercise_before_cash=.true.`: compare intrinsic at the pre-drop stock
  with continuation after the drop. This is the forward-time order of the
  [QuantLib step conditions](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/stepconditions/fdmstepconditioncomposite.cpp#L48-L125).
- `exercise_before_cash=.false.` (default): exercise and continuation both
  use post-drop stock.
- `expiry_before_cash` is separate. Its default is to apply final cash
  before evaluating terminal payoff; set it true to ignore a cash event
  at expiry. For American options, exercise remains possible at times
  before expiry, even when the terminal payoff itself is after cash.

The backward step interpolates in stock separately for **every**
variance/short-rate pair. Below the positive stock grid it interpolates
from the absorbing-zero value. A put at zero follows a separate
rate-only equation and can still be exercised; its optimal decision
need not be immediate when rates are negative. The cash strip interface
solves each strike separately because fixed dollar amounts break
strike homogeneity. Strips with no operative cash retain one shared grid.
`cash_events` in the result counts the positive drops applied, including
any applied at expiry.

## Verification

- The tensor fixture moves an affine continuation value from 2130 to 2125
  on a line where both non-stock indices are nonzero. It also checks the
  zero floor and that values are not borrowed from other state lines.
- At European expiry, an after-cash call equals a no-cash call at strike
  K+D; the put equals the no-cash put spread P(K+D)−P(D). Cases with both
  strikes inside the numerical grid, signed rates at zero spot, and exact
  cash-free/zero-amount equivalence are covered.
- The existing independent correlated Gaussian quadrature fixture
  supplies before/after Bermudan values in the constant-variance limit.
  For the example $12 drop, the $95 call is roughly $9.71 before or
  $7.03 after, while the $105 put is $16.81 before or $17.64 after.
- The recorded [two-drop comparison](../benchmarks/heston_hw_fd_cash_comparison.csv)
  has two QuantLib 1.41 native Heston checks (zero rate volatility), and
  four independent three-factor Monte Carlo checks with estimated
  standard errors; cases 2 and 3 are pre/post exercise respectively.
  The Fortran comparison driver is `tools/verify_heston_hw_cash.f90`.
  Compile it against the FPM library and run from the project root.

### Why unpatched QuantLib 3D cash prices are not the reference

The [pinned QuantLib 1.44 handler](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/utilities/fdmdividendhandler.cpp#L60-L95)
steps along one non-stock axis at a time. It misses the variance/rate
combinations where both indices are nonzero. In an actual compiled
QuantLib 1.44 European test, a $5 drop at expiry and K=$100 produced
$8.80967; the no-cash K=$105 call required by the payoff identity
produced $6.47210. The no-cash K=$100 call was $8.93004. Reproduce this
with `tools/check_quantlib_heston_hw_cash.py`. This discrepancy does not
affect the previous cash-free QuantLib comparisons; the two-factor limit
does not have two non-stock mesh axes.
