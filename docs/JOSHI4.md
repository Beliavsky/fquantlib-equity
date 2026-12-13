# Joshi4 binomial pricing

This is a targeted Fortran port of the
[QuantLib 1.44 Joshi4 tree](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/lattices/binomialtree.cpp#L126-L161).
Use `scheme=tree_joshi4` in `qf_tree::binomial_price` or scheme 4 in
`tree_prices`. It supports flat Black–Scholes with continuous dividend
yield, European and American calls and puts. It does not support discrete
cash dividends or exercise-date calendars. CRR remains the default.

```sh
fpm run --profile release tree_prices < fixtures/tree_joshi4.txt
```

Joshi4 uses a separate fourth-order binomial probability approximation
for each Black–Scholes d-value, rather than Leisen–Reimer's Peizer–Pratt
inversion. The stock tree is strike-specific. An even request below the
limit uses the next odd count consistently in factors, discounting and
rollback. A stochastic Joshi4 grid needs at least three steps after
normalization; the maximum is 8,191. At expiry or zero volatility the
existing deterministic shortcuts apply. Coarse grids in the wings can
give an invalid probability or reverse the order of up and down moves.
The pricer reports `tree_bad_probability` rather than clipping the
probabilities or using a different tree. Increase the step count or
select another scheme explicitly.

## Matched-tolerance test

```sh
python tools/check_tree_joshi4.py PATH_TO_TREE_PRICES --output benchmarks/tree_joshi4.json
```

The script reruns both CRR and Leisen–Reimer to confirm their prior
prices, then reuses the 144 contracts, analytic European references,
and refined American FD references (with the same refinement margins)
from [the Leisen–Reimer test](LEISEN_REIMER.md). It uses the first tested
grid satisfying the target on that and every finer tested grid, through
1,537 steps. These are step counts, not timing ratios. The Fortran
port matched 432 QuantLib prices within $1.33e-10 per share at 17, 65
and 257 steps. Four of 144 cases were rejected at 9 steps, and none
were rejected at the finer grids on this panel.

- **One cent:** all 36 American puts passed with both strike-centered
  methods by the largest grid. Joshi4 used fewer steps in 1 case,
  Leisen–Reimer in 5; 30 tied. Both medians were 9, the smallest grid
  tested. CRR's median was 161.
- **One tenth of a cent:** both strike-centered methods passed all 36
  American puts, compared with 20 for CRR. Joshi4 used fewer steps than
  Leisen–Reimer in 6 cases, Leisen–Reimer in 4, with 26 ties. In the 20
  cases where all three met the tolerance, the median was 65 steps for
  either strike-centered tree, versus 641 for CRR.
- **Where CRR beat Leisen–Reimer:** Joshi4 tied Leisen–Reimer on all
  three American puts that CRR beat at the tighter tolerance. These
  were strike 110 vs. spot 100, with 30-day, 1-year and 2-year
  expiries. The three CRR grids were 49/513/769, versus 65/769/1,537
  for both strike-centered methods.
- **European prices:** at one tenth of a cent, Joshi4 used fewer steps
  than Leisen–Reimer in 42 of 72, vs. 16 the other way and 14 ties.
  Analytic Black–Scholes remains the natural choice for this setup.

On this panel Joshi4 is a useful alternative, not a clear improvement
on Leisen–Reimer for American puts.
