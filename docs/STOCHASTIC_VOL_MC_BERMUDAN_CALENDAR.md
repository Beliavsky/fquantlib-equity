# Bermudan calendars with leg-specific exercise

This is a **qf-equity extension**, not a new QuantLib port.
The `sv_bermudan_calendar` CLI shares Heston or Bates paths across
legs with different expiries and different exercise schedules. Each
leg fits its own Longstaff–Schwartz policy using spot and variance
on a training sample. On independent pricing paths the position
sums individually discounted payoffs at each leg's chosen stopping
date, and reports a paired Monte Carlo standard error.

```sh
fpm run --profile release --target sv_bermudan_calendar -- 100 .09 .01 0 1 0 .3 -.5 --bates=.9:-.2876820724517809:0 --leg=P:100:.50:-1 --leg=P:102:.75:1.25 --exercise=1:.25 --exercise=2:.40 --train=65536 --paths=262144 --seed=51
```

Inputs through the model parameters and the `--leg` syntax match
[`sv_european_calendar`](STOCHASTIC_VOL_MC_CALENDAR.md).
Give each early date as `--exercise=LEG:TIME`, with legs numbered
starting at 1 in input order. Times for a particular leg must be
increasing and strictly before its own expiry; valuation time zero
is allowed. In dated mode both expiries and exercises are ISO dates.
Expiration is automatic and a leg without any early dates is
European. Dated rates and yields are integrated to each event.

The pure `heston_bermudan_mc_calendar` and
`bates_bermudan_mc_calendar` functions in `qf_sv_mc_calendar` accept
an array of `qf_exercise:exercise_schedule` objects. Construct an
empty schedule with `make_exercise_schedule` for any European leg.
The output includes each leg's fraction of paths stopped early
and the actual number of training and pricing paths. A union of
exercise and expiry dates defines the simulation grid. Equity
jumps are aggregated independently over each interval, not just
between expiries. Nothing optimizes exercise jointly across legs.

With no early dates, prices and standard errors are seeded-identical
to the European calendar. For a common expiry and identical
nonempty schedules, the function calls the existing weighted
Bermudan strip, preserving that seeded result. Fixed cash dividends are supported; the stock control variate is
not available in this calendar command. For a common schedule
with a stock control, use the existing strip. Reported sampling
error does not include bias from the exercise fit or time grid.

## Fixed cash dividends

Use `--cash=TIME:AMOUNT` for each payment, in increasing time order.
In dated mode `TIME` is an ISO date; otherwise it is a year fraction.
Cash dates must be after valuation and no later than the latest
expiry. The same ideas are available in Fortran via
`dividends=`, `exercise_before_cash=`, and `expiry_before_cash=`.

Both payoff conventions default to **after** the cash drop.
Use `--exercise-before-cash` for early exercise or
`--expiry-before-cash` for expiration, independently. The matching
`--exercise-after-cash` and `--expiry-after-cash` flags explicitly
restore the defaults. A leg expiring before a given dividend is
not exposed to that dividend. If the short leg expires on the
dividend date, its payoff sees the selected side of the drop, but
a continuing leg always proceeds from the **post-drop** stock.
At a simultaneous exercise and dividend, the regression also
uses the post-drop spot (and unchanged variance) for continuation.

The event grid splits jump increments at every cash date, even
if no leg exercises or expires there. A cash drop that reaches
zero absorbs the stock; exercise of a remaining put at zero is
evaluated using the best remaining discount factor for that leg.
With no early dates, this command also prices cash-dividend
European calendars. The no-cash European CLI is unchanged.

Verification includes independent Poisson enumeration for a
pure-jump pair with different decision dates and maturities,
schedule permutation, and the European and common-schedule limits.

For the example above the estimated signed position was 3.71783866
versus 3.72237600 from independent enumeration. The paired standard
error was 0.01502554 versus 0.01500236 from the exact second moment.
The early-exercise fractions were approximately 20.2% and 30.3%.

```sh
python tools/test_sv_bermudan_calendar_cli.py path/to/sv_bermudan_calendar path/to/sv_european_calendar
```

The deterministic cash test uses a 120 spot, 4% rate, two strike-100
calls expiring at 0.50 and 0.75, and cash of 8 at 0.50 and 6 at 0.60.
The shorter call is 21.98013 before the coincident drop or 14.13854
after it. The longer call is 15.11386 without the later dividend or
9.25614 with it, regardless of the shorter leg's convention. An
independent pure-jump Bates enumeration with a simultaneous
short-leg expiry and long-leg exercise gave a paired standard
error of 0.03568454 versus 0.03567205 in Monte Carlo.
