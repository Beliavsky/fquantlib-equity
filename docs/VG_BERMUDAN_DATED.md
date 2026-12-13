# Dated Bermudan Variance Gamma

**qf-equity extension, not a QuantLib port.** Use
`vg_bermudan_dated_price` or `vg_bermudan_dated_strip` in
`qf_vg_bermudan` to price a common exercise schedule using two
deterministic discount curves. The VG parameters remain constant.
The rates and continuous dividend-yield curves share a valuation
date. Build them with `make_discount_curve` and convert ISO dates
to Gregorian ordinals with `iso_day`. The clock is Actual/365 Fixed.

```fortran
put = vg_bermudan_dated_price(qf_put,100._dp,100._dp,iso_day("2028-12-31"), &
          rates,yields,vg_parameters(.22_dp,.21_dp,-.28_dp), &
          exercise_days=[iso_day("2028-07-01")],half_points=768)
```

Omit `exercise_days` or pass an empty array for European exercise.
Otherwise dates must be strictly increasing and in the interval
[valuation, expiry). Include valuation only to allow immediate exercise.
Expiry is implicit. The pricer returns the same result type and honors
the same grid controls as the [flat version](VG_BERMUDAN.md). The curves
must cover expiry; log-linear interpolation and optional extrapolation
follow `qf_discount`. Curve errors, including a valuation mismatch or
missing coverage, are returned as status codes. Underlying European
kernel limits and rollback limits still apply; this is not an engine
for stochastic rates. See the [cash-dividend extension](VG_BERMUDAN_CASH.md)
for fixed amounts at specified dates.

The price of a European leg depends only on the factors to expiry.
At each early decision the Bermudan rollback instead uses the ratio
of rate factors and the ratio of yield factors, both to the next
decision and to expiry. Transition kernels can be reused only when
the length of the interval and both discount factors match.
Because carry is deterministic, an extra curve pillar between decisions
does not matter if the factors at all decision dates and expiry agree.
For European strike strips with supplied factors rather than dates,
use `variance_gamma_discount_strip` in `qf_variance_gamma`.

```text
fpm run --profile release vg_bermudan_dated_demo
```

The demo keeps both maturity factors fixed. The European ATM put
stays $8.06491. With a single decision the Bermudan put is $8.28454
on the flat curves, $8.06650 with front-loaded rates and yield, and
$8.62368 with back-loaded rates and yield (1,537-node grid).

Twelve independent one-date Bessel-density quadratures and six
independent quarterly density convolutions agree with the refined
grid within $0.00011 per share in the packaged benchmarks. The
quarterly case uses equal time intervals with different deterministic
carry on each. Tests also cover flat-curve equivalence, an interpolated
exercise schedule, leap-year dates, unused pillars, extrapolation,
date validation and immediate exercise. The Python generator
`tools/generate_vg_dated_reference.py` is optional; the Fortran tests
use the supplied reference CSVs.
