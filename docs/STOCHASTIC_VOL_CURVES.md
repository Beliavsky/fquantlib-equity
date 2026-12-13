# Dated curves in the Heston and Bates grid pricers

This is a qf-equity extension, not a translation of a new QuantLib engine.
The Heston and Bates finite-difference pricers now accept the same
`forward_path` type as the Black–Scholes grid. Use a dated
`discount_curve` to build each path with `discount_forward_path` from
`qf_discount`. Curves use Actual/365 Fixed, log-linear interpolation of
discount factors, and optional last-forward extrapolation.

Supply `rate_path=` and/or `yield_path=` to replace the corresponding
flat rate or yield. The matching positional input is still required; use
a finite placeholder such as `0._dp`. An omitted path keeps the matching
flat input. The last endpoint of each path must match maturity. Forward
rates and yields must be within [-0.5, 0.5], in annual decimal units. A
path with equal rates throughout uses the same time grid and operators
as a flat-rate input.

Both curves are on calendar time, not the optional diffusion clock.
They enter both equity carry and discounting. The solver steps exactly
to each change, merging the changes with discrete dividends, exercise
decisions and diffusion-clock changes. Cash jumps still take place at
the specified dividend time. A scheduled decision at the same time is
post-dividend by default or pre-dividend with
`exercise_before_cash=.true.`. Continuous American exercise can use
both sides of a dividend. If modeling the same dividends in both forms,
avoid double counting cash amounts and the continuous yield.

## Fortran

```fortran
! r_curve and q_curve are discount_curve objects with a common valuation.
call discount_forward_path(r_curve, expiry, rates, status)
if (status /= qf_ok) error stop 'Rate curve does not cover expiry'
call discount_forward_path(q_curve, expiry, yields, status)
if (status /= qf_ok) error stop 'Dividend curve does not cover expiry'
t = actual_365_fixed(valuation, expiry)
out = heston_fd_price(qf_put, 90._dp, 100._dp, t, 0._dp, 0._dp, model, &
                      american=.true., rate_path=rates, yield_path=yields)
```

The same path keywords work with `bates_fd_price`. Delta and gamma hold
the curves fixed along with the other model inputs. The analytic
Heston/Bates and implied volatility interfaces are unchanged.

## Command-line example

```sh
fpm run --profile release --target heston_fd_vanilla -- --greeks --valuation-date=2024-01-01 --curve=fixtures/sv_rate_path.csv --dividend-curve=fixtures/sv_yield_path.csv < fixtures/sv_dated_curve_inputs.txt
```

Both curve files use the header `date,discount`; for the yield curve
the discount column is the continuous-dividend factor
`exp(-integral(q dt))`. Either curve flag can be used independently.
A valuation date replaces the maturity-in-years **field** with an ISO
expiry date, without changing other fields or the output. Cash and
exercise event rows still use **year fractions from valuation**, even
in this dated mode. The example also runs with flat carry if the two
curve flags are omitted. The flat inputs in those rows are 4% and 1%.
Extrapolation is off unless enabled independently with `--extrapolate`
for rates or `--dividend-extrapolate` for yields.

In this deliberately exaggerated synthetic example the dated and flat
curves have identical discount factors at expiry. For no-cash European
options the two results agree up to grid error. For American options
the discounting and stock carry before expiry matter: the example put
moves from about 11.22 to 20.68 under Heston, and from 12.53 to 20.98
under Bates (see the native test). This is a model demonstration, not
a claim about typical market effects.

```sh
fpm test --profile release --target test_sv_curves
python tools/compare_quantlib_sv_curves.py path/to/heston_fd_vanilla --jobs 4
```

The native tests also verify the deterministic limit at a coincident
curve knot, cash dividend and exercise decision; the constant-variance
limit against the one-dimensional solver; European prices against
analytic engines; and exact equality for explicit flat paths. The
optional Python test uses QuantLib 1.41 log-linear discount curves with
analytic European and finite-difference American prices.
