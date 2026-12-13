# Dated carry for three-factor Bermudan options

This **qf-equity extension** adds nonflat interest-rate and continuous
dividend-yield curves to the [three-factor Bermudan pricer](HYBRID_HW_BERMUDAN.md).
It also supports [fixed cash dividends](HYBRID_HW_CASH.md) and their existing
pre/post exercise and expiry conventions.

Use `hybrid_hw_bermudan_dated_strip` from `qf_hybrid_hw_bermudan`. Supply the
two `discount_curve` objects, a Gregorian ordinal expiry, and a sorted vector
of pre-expiry exercise days (time zero allowed). Optional cash days and amounts
are parallel vectors. The curves must have the same valuation day and both
cover the expiry, subject to each curve's explicit extrapolation setting.
Option date fractions use Actual/365 Fixed. The dated entry point takes Heston,
Hull–White and correlation parameters from the model object; its flat carry
and horizon fields are replaced by the curve inputs. The year-fraction scalar
and strip routines also accept optional `rate_path` and `yield_path` inputs.
See `app/hybrid_hw_curves_demo.f90` for a complete example.

## Why the curve dates matter

The path step integrates forward carry between grid points and uses the
cumulative risk-free factor at each cash-flow time for the normalized
inverse numeraire. The stochastic rate factor is centered against the
deterministic term structure, so a jump in the curve's instantaneous
forward at a pillar is not a stochastic jump. Curve knots do not add
simulation steps: their effects are integrated through the discount
ratios. The ranked policy uses the same underlying rate-factor information
at a decision date. No-curve calls still use the original flat path.

With no cash drops, changing discount factors strictly between the
decision dates does not change the exact value if factors at every
decision date and expiry are held fixed. With cash, the factors at each
cash-drop date matter too. For example, a different carry to the first
drop changes the stock from which a fixed cash amount is subtracted,
even if the initial discount factors at exercise and expiry are unchanged.

## Checks

A three-year test uses spot and strike 100, equity volatility 23%, rate mean
reversion 0.25, rate volatility 0.06 and stock–rate correlation −0.35. Cash 30
drops at year 0.5; exercise is allowed at year 1 and at expiry. At exercise
and expiry both curves match the flat rate 4% and yield 3% factors. The
curve changes are isolated at the dividend date: increase the rate log
discount there from 0.020 to 0.035, or the yield log discount from 0.015
to 0.028. Interpolate log discount factors linearly.

| Isolated change | Bermudan call change | Independent Gaussian reference | Bermudan put change | Independent Gaussian reference |
| --- | ---: | ---: | ---: | ---: |
| Rate discount at cash date | +0.10010 | +0.10108 | −0.35000 | −0.35255 |
| Yield discount at cash date | −0.08699 | −0.08722 | +0.31148 | +0.31127 |

The independent reference conditions on the exact Gaussian state at
exercise, then applies the Black formula with the conditional Hull–White
bond and dividend discount to obtain continuation. It uses the same
Gaussian draws for both curve shapes, not the fitted exercise policy.
An intervening-curve control matching **all three** event dates left
both prices unchanged to roundoff on the same paths. The tests also
check equivalent flat dated inputs, valuation and coverage errors, and
the one-drop European put–call identity with the absorbing-zero correction,
including a stochastic-variance case using analytic Heston–Hull–White
for the pre-drop put.

```sh
fpm run --profile release hybrid_hw_curves_demo
fpm test --profile release test_hybrid_hw_curves
```
