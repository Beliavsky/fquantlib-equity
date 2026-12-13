# Dated funding and dividend curves on the three-factor FD grid

This **qf-equity extension** connects the
[Heston–Hull–White finite-difference solver](HESTON_HW_FD.md) to the existing
dated discount-curve and cash-event types.

```text
fpm run --profile release heston_hw_fd_dated_demo
fpm test --profile release test_heston_hw_fd_curves
```

Use `heston_hw_fd_dated_price` for a scalar or `heston_hw_fd_dated_strip`
for multiple strikes on one side. Pass an expiry day and two
`qf_discount::discount_curve` objects with the same valuation day. Construct
calendar days with `qf_dates::iso_day`. The dividend-yield curve contains
factors for the continuous yield, not fixed cash payments. Pass fixed
dividends with paired `cash_days=` and `cash_amounts=` arguments.
European exercise is the default; set `exercise_days=` for Bermudan, or
`american=.true.` for the time-stepped American approximation. Dates and
curves use Actual/365 Fixed. The original year-fraction APIs also accept
optional `rate_path=` and `yield_path=` forward paths.

```fortran
price = heston_hw_fd_dated_price(qf_call,100._dp,95._dp,expiry, &
    rate_curve,yield_curve,model,hw,stock_rate_corr, &
    exercise_days=[first_decision],cash_days=[ex_date],cash_amounts=[12._dp], &
    exercise_before_cash=.true.)
```

Curve factors are log-linear between pillars. That makes each instantaneous
forward constant inside its own interval. The grid splits exactly at both
sets of pillars and all exercise/cash events; an exact coincidence is one
node and does not duplicate the cash or exercise. It uses the funding
forward active in that interval, not the average risk-free yield to expiry.
The centered Hull–White short-rate factor is shifted by

`f(0,t) + 0.5 * rate_vol**2 * B(t)**2`, with `B(t)=(1-exp(-a*t))/a`.

This is the usual Hull–White curve-fitting shift
([QuantLib's formulation](https://github.com/lballabio/QuantLib/blob/v1.44/ql/models/shortrate/onefactormodels/hullwhite.hpp)).
The smooth part of the shift is evaluated at each time-step midpoint; the
same funding and discount operators apply to the absorbing-zero put grid.
The expiry curve remains an input to the model, not a calibration of the
volatility or mean-reversion parameters. Extrapolation is used only if
allowed when the curve was constructed. Flat curves collapse to one interval.
The grid's numerical domain requires absolute instantaneous forwards at
most 50% and caps each forward path at 4,096 intervals.

## Verification

With independently placed rate and yield knots and a negative funding forward
in one segment, nonflat European parity missed by only $0.00000057 per share.
A put forced to zero stock halfway to expiry recovered the supplied
risk-free discount factor to about 2.5e-9 (price gap $0.00000025 per share
at strike $100). Tests cover the constant-variance analytic limit, identical
flat curves, explicit extrapolation, event ordering and bad calendar inputs.

In a separate Gaussian reference fixture, changing funding before the
cash event without changing expiry discounting moved an ATM Bermudan call
by +$0.10125 and its put by −$0.35256. The changes matched independently
computed quadrature to $0.00017 per share on this fixture. In the dated
demo, the matching no-cash European values differ by about $0.000005/share.

[Actual dated three-factor FD/MC comparisons](../benchmarks/heston_hw_fd_dated_mc.csv)
cover two cash payments, exercise before/after the first payment, nonmatching
curve pillars, and stochastic variance and rates. The four absolute gaps
were $0.029–$0.100 per share (all below 1.8 MC standard errors).
Compile `tools/verify_heston_hw_dated.f90` against the FPM library to
repeat those comparisons. They are synthetic tests, not a market calibration.
