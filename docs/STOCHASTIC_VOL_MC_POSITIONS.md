# Signed positions and paired error bars

This is a **qf-equity extension**, not a new QuantLib port.
Price a bundle of independently exercisable Heston or Bates options
with `sv_bermudan_strip`. Add a signed quantity as the third field
of a contract, `--contract=RIGHT:STRIKE:QUANTITY`. When at least one leg
has an explicit quantity, an omitted quantity is +1 and the CSV adds
a quantity column and a final `TOTAL` row. Positive quantities are long,
negative quantities short. Leg prices remain per unit. The total can be
negative and its confidence interval is not clipped at zero.

```sh
fpm run --profile release --target sv_bermudan_strip -- 100 .5 .03 .012 .0484 1 .0484 0 0 --contract=C:100:1 --contract=C:101:-1 --price=262144 --seed=49
```

The position totals the signed, individually discounted cash flows
on each held-out path and computes its own standard error from those
totals. Each leg keeps its own exercise policy and stopping time.
This accounts for correlation without storing a payoff matrix. It
does not solve an option with joint exercise rights. The standard
error is conditional on the fitted policies, not a measure of
time-grid or exercise-policy error.

The Fortran entry points are the pure subroutines
`heston_bermudan_mc_position` and `bates_bermudan_mc_position`, in
`qf_heston_lsm` and `qf_bates_lsm`. After model parameters (and the
Bates jump parameters), pass a quantity array, a per-leg result
array and one `sv_mc_position` output. Shared optional inputs follow
the strip API. Quantities must be finite and at most 1e12 in absolute
value. A failed leg with a nonzero quantity invalidates the total;
zero-quantity legs do not affect it.

Weighted strips simulate jointly even when the unweighted path would
return analytic European prices or use the separate flat
constant-volatility engine. In those limits their leg outputs are
joint simulation estimates, not the prior shortcut results. This
also allows a control fit in a weighted European position. Without
quantities, the existing strip behavior and CSV are unchanged.

If `--stock-control` is enabled, the position uses the weighted sum
of its independently trained leg coefficients. The total reports
the same raw and adjusted estimates and error bars as for each leg.
Fixed cash dividends and the stock control still cannot be combined.

The exact 100/101 call spread has discounted payoff SD 0.48792789;
treating the two legs as independent instead gives 14.18807263. For
the same-strike European call-minus-put, the raw stock payoff is
linear and the stock control eliminates sampling error to roundoff.
The native tests also check a cash-dividend Bermudan example in
which the call exercises before the second dividend on some paths
while the put holds to expiry.

With 262,144 paths the call spread price was 0.47339233 versus
0.47214735 analytically; its paired standard error was 0.00095319
rather than 0.02773078 from the two independent-leg error bars.
The weighted Bermudan cash position was -4.78100807 versus
-4.78904405 from independent Poisson enumeration, with a paired
standard error of 0.02609653 versus 0.02611179 from the enumeration.
