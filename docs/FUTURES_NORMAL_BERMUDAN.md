# Scheduled exercise under Bachelier futures dynamics

This qf-equity extension prices premium-style European and Bermudan
calls and puts on a signed futures price. It complements
[European Bachelier](FUTURES_BACHELIER.md) and
[scheduled Black–76](FUTURES_BERMUDAN.md); it is not a QuantLib port.

```sh
fpm run --profile release futures_normal_bermudan < fixtures/futures_normal_bermudan.txt
```

Use `qf_futures_normal_exercise::bachelier_bermudan_option` for one option
or `bachelier_bermudan_strip(market,side,strike,volatility,exercise_days,half_grid,out)`
for aligned arrays. Inputs are the observed futures quote, a strictly sorted
list of exercise dates (Gregorian ordinals), and one expiry discount factor
interpreted as flat, deterministic funding. Both the futures price and
strike may be negative, zero, or positive. Supply annual normal volatility
in futures-price units per square root year, not percent. The option
expiry, not futures maturity, determines ACT/365 Fixed tenor. The list may
include valuation if immediate exercise is allowed. Expiry is always
eligible; omit pre-expiry dates for exact European prices. Only margining
style 1 is supported here; results are per-unit upfront premiums.

CLI format: first the case count, then for each case a line
`valuation_date option_expiry futures_maturity futures_price expiry_discount margining nlegs half_grid nexercise`,
then one ISO date per exercise entry, then `nlegs` lines of
`side strike normal_volatility`. Side 1 is a call; -1 is a put. Output
contains scheduled price, analytic European price, their difference and
per-leg status. The expired/fixing rules follow European Bachelier. This
first implementation does not return exercise-adjusted Greeks or price
continuous American, daily-margined, calendar-aware, or delayed exercise.

## Rollback and numerical limits

Normalize each leg by its total terminal normal standard deviation so a
single grid spans ±12 standard deviations around the observed futures.
The last continuation value is analytic. For each earlier interval the
solver applies the Gaussian transition to piecewise-linear interpolation:
symmetric, nonnegative hat weights integrate the normal transition and
are shared across the strike strip. Weights outside the 9-standard-deviation
neighborhood are omitted, with normalization that preserves constant and
affine functions. At the grid ends values continue with the corresponding
intrinsic slope. Intrinsic is applied only on eligible dates.

Use 32–4096 intervals per half-grid. Increasing `half_grid` reduces
interpolation error; it does not widen the domain. With genuinely
scheduled, positive-rate, positive-volatility legs, a strike more than ten
terminal standard deviations from the current futures price is reported
as outside the supported grid (status 13; European comparison remains
available). Nonpositive flat rates give the exact European result by
convexity; at zero volatility and positive rates the first allowed
exercise date is optimal if in the money. The reported difference is
not clamped, so distinguish very small numerical residuals from exercise value.

## Validation

Run `python tools/check_futures_normal_bermudan.py EXECUTABLE OUTPUT.json`.
The optional reference script needs NumPy and SciPy, not QuantLib.
216 signed-price, one-date cases match independent Gaussian payoff
integration within 0.000108 per quote unit at 960 intervals per half-grid,
versus 0.00171 at 240. Twelve multi-date cases checked against an independent
arithmetic binomial lattice differ by at most 0.000236.

For a 91-day put with futures −20, strike −15, normal volatility 12 and
12% funding, premiums are 5.51017 European, 5.54676 with one pre-expiry
date, 5.56866 with weekly exercise, and 5.57247 with Monday–Friday exercise.
The synthetic weekday calendar omits no holidays.
