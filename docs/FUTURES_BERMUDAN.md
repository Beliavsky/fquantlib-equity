# Explicit exercise dates for lognormal futures options

This qf-equity extension accepts a shared list of exercise dates for
a mixed put/call strip. It keeps the premium-style, zero-carry,
flat-funding assumptions of [the American futures pricer](FUTURES_AMERICAN.md).
The underlying quote still belongs to the selected futures maturity;
only the option expiry sets the option tenor.

```sh
fpm run --profile release futures_bermudan < fixtures/futures_bermudan.txt
```

For a single option use the pure `bermudan_futures_option` from
`qf_futures_american`; for a strip, pass `exercise_days=` to
`american_futures_strip`. An omitted list retains continuous American
exercise. A present empty list, or one containing only expiry, gives
analytic European pricing. A provided list must be increasing without
duplicates and lie between valuation and expiry inclusive. Dates are
Gregorian ordinals (use `qf_dates::iso_day`). Expiry is always eligible and
may be omitted from the list. Include valuation only if immediate exercise
is allowed. Dates use a common, fixed time of day; no intraday cutoff,
exercise settlement lag, exchange holiday table, or clearing ledger is
inferred. At option expiry the supplied quote is treated as the fixing.
After expiry no fixing is inferred; the schedule no longer affects the price.

The shared FD grid steps exactly through each provided date; it takes
the pointwise maximum with intrinsic there, **not** at intermediate
time steps. At the far ends the boundary approximates discounted intrinsic
as if held to the next permitted exercise date. For zero volatility and
positive rates, an in-the-money option exercises at the first eligible
date. Under flat nonpositive rates, European valuation remains optimal.
The same grid code supports the existing continuous American path,
which is unchanged for inputs that omit the list.

CLI: supply the case count, then a header per case:
`valuation_date option_expiry futures_maturity futures_price expiry_discount margining nlegs nx nt nexercise`.
Then give one date per line for the `nexercise` entries and then one line
per leg with `side strike volatility`. Status meanings and Greeks
are those of the American API. The shared-grid schedule implementation
does not combine exercise with cash jumps or nonzero underlying carry.

## Verification

`python tools/check_futures_bermudan.py BERMUDAN_EXE AMERICAN_EXE OUTPUT.json`
compares 216 cases with QuantLib's finite-difference
[BlackProcess pricing route](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/fdblackscholesvanillaengine.hpp)
and 72 one-date cases with independent Gaussian integration of the
max of exercise and European continuation. The business-day benchmark
uses Monday–Friday schedules with no holiday exclusions; this compares
exercise frequency while holding the variance clock fixed, not an
exchange-specific exercise recommendation.

Maximum errors are 0.000159 versus QuantLib and 0.000122 versus
independent integration, per quote unit. In the futures-100, one-year,
5%-funding, 20%-volatility case, the 115-strike put is worth 17.50386
with weekly exercise, 17.50712 with Monday–Friday exercise, and
17.50835 with continuous exercise. Continuous exercise adds only
0.00123 over the weekday schedule in that case. The size of this
difference is not universal.
