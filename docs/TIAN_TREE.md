# Tian tree and shared binomial strips

**Targeted QuantLib port.** The [Tian tree](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/lattices/binomialtree.cpp#L87-L109)
matches the first three raw moments of the one-step lognormal stock.
The native implementation uses algebraically equivalent factors to
avoid subtracting nearly equal quantities at small step variance.
Use `scheme=tree_tian` (5) in `qf_tree::binomial_price` or the
`tree_prices` command. Unlike Leisen–Reimer and Joshi4, Tian accepts
even step counts without promotion. CRR remains the default.

**qf-equity extension.** `binomial_strip(sides,s,strikes,t,r,q,vol,steps,american,scheme)`
prices aligned strike and side arrays. For Tian and both CRR variants,
the engine builds one set of stock transition factors and evaluates
each stock node once per tile of up to 64 contracts, then updates all
active option values at that node. Each strike keeps its own exercise
decision. Leisen–Reimer and Joshi4 still use separate trees per strike.
Prices and statuses are kept in the original order. An invalid option
does not prevent pricing the others. The implementation requires no
third-party libraries and has no persistent mutable cache.

All schemes here use flat Black–Scholes inputs, continuous proportional
dividend yield and European or American exercise. No discrete cash
dividends, dated curves or exchange exercise calendars are inferred.

```sh
fpm run --profile release tree_strip_prices < fixtures/tree_tian.txt
```

Input: a strip count, then per strip
`MODE SCHEME AMERICAN STEPS SIZE SPOT YEARS RATE YIELD VOL`, followed by
`SIZE` lines with `SIDE STRIKE`. Use side -1 for puts and 1 for calls;
American is 1 for American and 0 for European. Scheme 1 is risk-neutral
CRR, 2 is QuantLib CRR, 3 is Leisen–Reimer, 4 is Joshi4, and 5 is Tian.
Mode 0 prices without timing; mode 1 times the strip implementation;
mode 2 times repeated scalar calls. The reported time is per entire
strip even though it appears on each row. Check each row's status.

## Benchmark methodology

```sh
python tools/check_tree_tian.py PATH_TO_TREE_STRIP_PRICES --output benchmarks/tree_tian.json
```

Reuses the analytic European and refined American FD references for
144 contracts from the preceding comparison and adds a 42-price
American strip (calls and puts at 21 strikes across 70–130, spot 100,
one year, 6% funding, 2% yield, 35% volatility). For each strip and
algorithm, choose the first tested grid at which **every** price stays
within the target at that and all finer tested grids (through 1,537
steps). The absolute price difference includes the FD refinement gap
as a conservative margin for American options. This is a test-panel
criterion, not a certified error bound or a live choice of step count.
CPU timings exclude I/O and reference pricing and use the median of
five timed batches. They are specific to the included workloads and
build. A fixed-grid comparison isolates the benefit of sharing from
the effect of different convergence rates.

## Results

The Fortran Tian prices matched 558 QuantLib 1.44 prices at the same
step counts within $1.32e-10 per share. Shared and scalar Tian/CRR
prices were identical on the comparison runs, and the previous tree
prices changed by no more than $1.65e-11 per share.

On the 42-price strip, all methods met the one-cent target:

| Method | Steps | Median CPU time, entire strip |
| --- | ---: | ---: |
| Shared Tian | 385 | 1.38 ms |
| Shared CRR | 385 | 1.92 ms |
| Leisen–Reimer | 193 | 3.05 ms |
| Joshi4 | 193 | 3.46 ms |

The timing order between the two shared methods should not be
treated as a property of the lattice formulas: both use the same
rollback kernels. At fixed 257 steps, the batched Tian implementation
took 0.58 ms vs. 5.30 ms for separate scalar calls at the same prices.
This measures the whole batching implementation, which shares stock
nodes and updates a contiguous set of option values.

For the nine smaller American strips, the fastest one-cent method
varied. At one tenth of a cent, Tian and CRR met the whole-strip
tolerance on only three of those nine, versus eight for Leisen–Reimer
and Joshi4. None of the four met the tighter target over all 42 prices
at every tested grid from a candidate through 1,537 steps. The
results do not support a universal change of default.
