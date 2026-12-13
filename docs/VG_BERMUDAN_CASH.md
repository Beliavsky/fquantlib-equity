# Cash dividends in Bermudan Variance Gamma

**qf-equity extension, not a QuantLib port.** The flat and dated
Bermudan VG APIs in `qf_vg_bermudan` accept fixed per-share cash
dividends. Between events the process is unchanged. At a cash event
the stock becomes `max(0, S_before - cash_amount)`. Zero is absorbing.

For `vg_bermudan_dated_price` and `vg_bermudan_dated_strip`, pass
`cash_days` (sorted Gregorian ordinals) and `cash_amounts` together.
For the flat versions pass a `dividends` schedule built by
`make_cash_dividends`. Cash dates must be after valuation and no later
than expiry. A decision need not be a cash date, and a cash date does
not create an exercise opportunity.

- On a common cash and early-exercise date, `exercise_before_cash=.true.`
  (the default) uses the pre-drop spot for intrinsic value.
  With `.false.` it uses the post-drop spot. Continuation uses the
  post-drop spot in both cases. This convention applies to all coincident
  decisions in that call.
- If a positive cash payment falls on expiry, specify
  `expiry_before_cash` explicitly. With `.true.`, exercise at expiry pays
  before the drop and that drop is ignored. With `.false.` it pays after
  the drop. This choice is independent of `exercise_before_cash`.
- `european` is the expiry-only price **with the same dividends and
  expiry convention**. `premium` measures early exercise only.

```fortran
call_strip = vg_bermudan_dated_strip(sides,spot,strikes,expiry,rates,yields,model, &
    exercise_days=[exdate],cash_days=[exdate],cash_amounts=[12._dp], &
    exercise_before_cash=.true.)
```

```text
fpm run --profile release vg_bermudan_cash_demo
```

## Implementation and checks

Both the European and Bermudan values are rolled back using piecewise
linear spot interpolation and the existing European VG prices of
the slope changes. At a cash event, interpolate the rolled-back value
at the post-drop spot, then compare with intrinsic value if that
date is exercisable. The true zero-stock value is discounted
separately and updated at exercise dates. The fixed cash amount is
normalized by each strike, so cash contracts share interval option
kernels but not continuation grids. An omitted/zero-cash schedule uses
the original no-cash pricer unchanged.

Use `half_points` and `log_span` to check resolution and range near
dividend and exercise kinks. For stochastic cash rollback, the strike
plus all effective drops must fit below the upper grid limit, in
addition to the initial spot lying inside the grid. Large strips and
very dense schedules are subject to a rollback work limit. The API
supports deterministic rates and continuous yield between cash dates,
but not continuous American exercise.

In the one-year reference case with a $12 midyear cash dividend, the
ATM call is about $7.13 with pre-drop exercise or $4.66 with post-drop
exercise. Eight one-dividend checks against nested direct density
quadrature and eight two-dividend checks against independent density
convolution agreed within $0.001 per share on the 1,761-point grid.
Additional checks cover expiry ordering via European call/put spreads,
the zero-cash limit, and zero-stock absorption with both positive and
negative rates. The included CSV references are used by
`test_vg_bermudan_cash`; the optional Python reference generator uses
SciPy/NumPy.
