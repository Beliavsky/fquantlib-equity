# Leisen–Reimer binomial pricing

Targeted port of QuantLib 1.44's
[LeisenReimer tree](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/lattices/binomialtree.cpp#L110-L130)
and its [Peizer–Pratt method 2 inversion](https://github.com/lballabio/QuantLib/blob/v1.44/ql/math/distributions/binomialdistribution.hpp#L116-L135).
The tree prices vanilla European and American calls and puts with flat
Black–Scholes inputs and continuous dividend yield, not discrete cash
dividends. CRR remains the default.

```fortran
use qf_equity, only: dp, qf_put
use qf_tree, only: tree_result, binomial_price, tree_leisen_reimer
type(tree_result) :: option
option = binomial_price(qf_put,100._dp,105._dp,1._dp,.06_dp,.015_dp,.25_dp,129, &
                        american=.true.,scheme=tree_leisen_reimer)
```

```sh
fpm run --profile release tree_prices < fixtures/tree_leisen_reimer.txt
```

The CLI reads a case count then rows with
`SIDE SCHEME AMERICAN STEPS SPOT STRIKE YEARS RATE YIELD VOL`. SIDE is
1 for calls or -1 for puts. SCHEME is 1 (risk-neutral CRR), 2 (QuantLib
log-drift CRR), 3 (Leisen–Reimer), 4 ([Joshi4](JOSHI4.md)), or 5 ([Tian](TIAN_TREE.md)). AMERICAN is 1 for early exercise
or 0 for European expiry. Output includes price, grid size, status,
and a strict exercise-now flag. Rates, dividend yield and volatility
are decimal annual inputs. Check status before using a result.

The tree uses strike-specific up and down multipliers, so it cannot
reuse a single stock lattice across arbitrary strikes. The two up
probabilities come from Peizer–Pratt inversions of the Black–Scholes
d1 and d2; pricing uses the risk-neutral probability and the
stock-numeraire probability helps set the multipliers. Small
probability tails are computed directly so the down multiplier
does not require subtraction of two nearly equal growth terms.
The American backward sweep compares continuation with the payoff
at every tree date. It does not model a calendar of actual listed
exercise dates.

Leisen–Reimer requires an odd step count. An even request below the
limit uses the next odd count everywhere (the tree, discounting,
and exercise grid). Compare QuantLib on odd grids; its generic
binomial engine separately constructs its time grid from the input
step count. The largest nondegenerate Leisen–Reimer grid is 8,191.
Refinement uses the promoted base count and the next odd count
above twice that base, capped at 8,191. For very large standardized
moneyness or an effectively degenerate tree the pricer can reject the
grid instead of returning a misleading value.

## Reproduce the comparison

```sh
python tools/check_tree_leisen_reimer.py PATH_TO_TREE_PRICES --output benchmarks/tree_leisen_reimer.json
```

The comparison uses 144 contracts (72 European and 72 American),
three tenors, four strikes, both sides and three rate/yield/volatility
regimes. European reference prices are analytic Black–Scholes.
American references use two QuantLib finite-difference resolutions;
their price difference is added as a conservative margin to the
measured error, not as a rigorous bound. For each algorithm the
reported step count is the first tested grid whose error, including the
margin, stays within tolerance on every finer grid in the panel. This
avoids crediting a lucky crossing of the tolerance on an oscillating
grid. Both algorithms use the same 15 tested odd step counts, from 9 to
1,537. Step counts measure convergence; they are not timings.

## Results

The Fortran port matched 432 odd-grid QuantLib 1.44 prices to within
$1.31e-10 per share. The maximum difference between the two final
American FD reference grids was $0.000175 per share.

| Contracts | Median CRR steps at $0.01 | Median LR steps at $0.01 | Pass at $0.001 (CRR / LR) |
| --- | ---: | ---: | ---: |
| European (72) | 193 | 9 | 40 / 72 |
| American puts (36) | 161 | 9 | 20 / 36 |
| American calls (36) | 161 | 9 | 21 / 35 |

All cases passed under both schemes at the one-cent tolerance by
1,537 steps. For American puts, Leisen–Reimer took fewer tested steps
in 29 of 36 cases at that tolerance; the rest tied. At $0.001,
CRR was faster in step count in 3 of the 20 puts where both met that
tighter tolerance. A result of 9 is at the lower bound of the tested
grids, not a claim that fewer than 9 steps would fail.

For the one-year at-the-money American put with spot 100, rate 6%,
yield 2% and volatility 35%, the FD reference was $11.991023. It took
25 tested LR steps versus 385 CRR steps at one cent. At one tenth of a
cent, LR took 129 steps and CRR did not sustain the tolerance within the
tested grids. These are synthetic benchmarks, not universal settings
or a reason to replace analytic pricing for European options.
