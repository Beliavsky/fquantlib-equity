# Escrowed cash dividends

**Targeted QuantLib 1.41 port.** We translate its
[cash adjustment](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/utilities/escroweddividendadjustment.cpp)
and [early exercise payoff](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/utilities/fdmescrowedloginnervaluecalculator.cpp)
in the [escrowed vanilla engine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdblackscholesvanillaengine.cpp).
The mesh, solver and API remain native qf-equity. See
[the attribution and license](../licenses/quantlib-escrowed-dividend.txt).

Set `escrowed=.true.` in `finite_difference_price`, `fd_implied_vol`,
`fd_implied_vol_batch`, `curve_fd_price`, or `curve_fd_iv`. The default
remains the spot-jump model. The new option supports constant input
volatility, flat or dated rate and yield curves, and European,
American, or explicitly scheduled Bermudan calls and puts (pass an
`exercise` schedule instead of the `american` argument for Bermudan).
As before, use only nonnegative fixed dividends strictly between
valuation and expiry. A schedule that leaves a nonpositive risky spot
returns an invalid status. Empty and zero-amount schedules follow the
ordinary no-cash path.

## What changes

In the escrowed model the grid is on risky spot, `X = S - B`. The
reserve `B` is the remaining cash dividends carried back from each
payment date using the risk-free discount divided by the dividend-yield
discount. `X` evolves continuously through the ex-date: the cash drop
comes from removing the paid amount from `B`, not from interpolating a
jump in `X`. Volatility applies to `X`, not to the full share price.
Early exercise uses the full share price `X + B`; delta and gamma are
reported with respect to full initial spot, holding the reserve fixed.

Bermudan exercise coincident with a cash date is pre-dividend in the
default escrowed model, as in QuantLib. In the flat-time FD price and IV
APIs, use `exercise_before_cash=.false.` to choose post-dividend
instead. American exercise can use both sides, as implemented by the
one-sided continuation and exercise limits. A zero-volatility stock
follows the same deterministic path in the two models. At expiry the
reserve is zero; this first implementation does not admit an expiry-day
cash flow, local-volatility callbacks, or quanto adjustments.

## Try it

```text
fpm run --profile release escrowed_dividend -- fixtures/escrowed_dividend_panel.txt
```

The CLI prints both model prices and, if a quote is supplied, both
model-consistent implied volatilities. For the side-by-side comparison,
both models exercise **before** a coincident ex-date on a Bermudan
schedule. Input is whitespace-delimited:

- Header: `CASE_COUNT SPACE_STEPS TIME_STEPS`.
- For each case: `SIDE STYLE SPOT STRIKE YEARS R Q VOL CASH_COUNT EXERCISE_COUNT QUOTE`.
  Side is 1 for calls or −1 for puts; style is 0 European, 1 American,
  2 Bermudan. Use a negative quote to skip both IV solves.
- Then one `TIME AMOUNT` row per dividend and one `TIME` row per Bermudan
  exercise date (excluding expiry). All times are years from valuation.
  The CLI uses flat rates/yields; for dated curves use the Fortran API.

For example, a one-year ATM American call, $12 cash dividend around
midyear, and 26% input volatility is about $7.67/share under escrow
versus $8.45 under spot jump. Using the same $7.67 quote gives 26.0%
versus 23.6% implied volatility, respectively. With only one exercise
date, the escrowed call is worth $7.67 on the ex-date just before the
drop, versus $5.67 if exercise is only available the following day.
These are synthetic examples; neither dividend model is the default
way to interpret a market quote independently of its assumptions.

## Verification

`tools/compare_escrowed_dividends.py PATH_TO_EXECUTABLE` compares 54
European/American/Bermudan prices to the QuantLib 1.41 Python binding
(maximum difference about $0.0011/share), and 12 scheduled-exercise
prices to independent SciPy normal quadrature (about $0.00056/share).
The native test also verifies delta and gamma against an analytic
European calculation, the discount/yield ratio at each dividend date
with nonflat curves, zero-dividend and zero-volatility limits, and IV
round trips. Python is only needed for independent reference checks.
