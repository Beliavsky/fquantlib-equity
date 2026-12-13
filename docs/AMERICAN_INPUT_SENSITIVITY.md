# Re-invert American quotes under spot and financing stresses

**qf-equity extension, not a QuantLib port.** The unchanged native
`american_european_smile` runner prices every case. A Python 3.10+
standard-library driver prepares scenarios and summarizes the result.
No original quote is widened, shifted, or repaired.

For each trial, the driver replaces spot and the flat rate in the
American solver. It then re-inverts the unchanged bid and ask,
recalculates the European prices, and uses the trial forward and
discount for the equivalent Black volatility. This differs from
changing only the reference forward after the European prices have
already been computed.

The forward anchor is supplied in the input. The driver adds the
change in cash-adjusted carry relative to that anchor:
`F_trial = F_input + G(S_trial,r_trial) - G(S_input,r_input)`,
where `G(S,r) = (S - sum(D_i exp(-(r-q)t_i))) exp((r-q)T)`.
This preserves any user-supplied difference from that simple carry model.
The continuous yield and cash schedule do not change. Here “financing”
means a stress to one flat rate, which changes discounting as well as
forward carry. It is not a separate stock-borrow curve fit.

Each converted European call/put pair gives a price-derived feasible
interval for the forward. “Compatible” means the tested forward is
inside that interval. The worst residual is the distance outside the
interval times the trial discount factor, in dollars per share. It is
not the width of the American bid–ask spread and is not an instruction
to widen quotes. Post-hoc forward coverage holds converted prices fixed
and is reported separately from actual tested-forward compatibility.

The summary reports both the complete current set and the fixed
baseline-available strike set. For example, 32/35 available with
31 compatible means 31/35 baseline successes, not 31/32 and not 31
of all input quotes. Candidates may gain a pair, lose one to an
unsupported inversion, or change both. They are never credited for
removing inconsistent quotes. A parity-compatible pair is not a
certificate of strike convexity or a market-arbitrage claim.

## Use

```sh
fpm build --profile release
python tools/reinvert_american_smile.py PATH_TO_NATIVE_RUNNER fixtures/american_european_smile.txt sensitivity.csv
python tools/test_reinvert_american_smile.py PATH_TO_NATIVE_RUNNER
```

Use `--spot-shifts 0 .5 .75 .85 1 1.2 --rate-shifts-bp -100 0 100`
for a Cartesian grid. Repeat `--case .75 100` for explicit (spot
dollars, rate basis points) scenarios; the baseline is always run.
Use `--space`, `--time` and `--jobs` for grid size and parallel jobs.

## SPY replay

The baseline is the [one-expiry SPY replay](AMERICAN_EUROPEAN_SMILE.md)
on September 15, 2022 for the September 23 expiry, using the
[HistoricalData.net sample](https://historicaldata.net/samples.html).
The previous distribution is the cash proxy; $390.12 and 2.76% are
used as spot and flat financing anchors. The option timestamp is not
verified against the spot close. Spot stresses of up to $1.20
(about 0.31%) and rate stresses up to ±100 basis points are
sensitivity inputs, not estimates of the actual market marks.
The carry effect of one percentage point over eight days is
only about $0.085 per share before the early-exercise adjustment,
so one short expiry is not enough to pin down spot and financing
separately.

```sh
python tools/prepare_american_european_spy.py options_sample_2022H2.zip local_spy.txt
python tools/reinvert_american_smile.py PATH_TO_NATIVE_RUNNER local_spy.txt local_screen.csv \
  --space 128 --time 192 --spot-shifts 0 .5 .75 .85 .90 1 1.2 --rate-shifts-bp -100 0 100
python tools/reinvert_american_smile.py PATH_TO_NATIVE_RUNNER local_spy.txt local_refine.csv \
  --space 320 --time 480 --case .75 100 --case .85 0 --case .93 -100 --case 0 100
```

Raw quotes, per-contract outputs, and vendor ZIP are not packaged.

### Result

Of 47 strikes with both original quotes, only 35 could be converted
on both sides at the baseline. The baseline forward was compatible
with none of those. On the 320×480 grid:

| Spot shift | Rate shift | Model | Price pairs | Compatible | Baseline-compatible / 35 | Worst residual among current pairs |
| ---: | ---: | :--- | ---: | ---: | ---: | ---: |
| $0.00 | 0 bp | Spot jump | 35 | 0 | 0 | $1.1657 |
| $0.00 | +100 bp | Spot jump | 35 | 0 | 0 | $1.0986 |
| +$0.75 | +100 bp | Spot jump | 40 | 39 | 31 | $0.0062 |
| +$0.75 | +100 bp | Escrowed | 40 | 39 | 31 | $0.0045 |
| +$0.85 | 0 bp | Spot jump | 40 | 39 | 29 | $0.0648 |
| +$0.93 | −100 bp | Escrowed | 42 | 40 | 28 | $0.1220 |

The +$0.75/+100 bp run gained eight price pairs and lost three
baseline pairs. One of the remaining baseline pairs still
disagreed. In contrast, the +$0.93/−100 bp escrowed run had more
compatible pairs across the current set but a materially larger
worst residual and fewer fixed-set successes. These runs show why
a headline overlap count alone is not a reliable fit objective.
Neither model reconciles all 47 originally paired quotes in
the tested scenarios.

Three 128×192 stresses also held the $389.6082 forward fixed:
spot shifts +$0.91475, +$0.82936, +$0.74400 at rate shifts −100,
0, +100 bp. They still gave different results because the American
exercise allowance and European conversion depend on spot and rate,
not just forward. The spot-jump model's worst residual across current
pairs was 10.06¢, 3.43¢ and 0.16¢, respectively. The last two
numbers do not determine the actual spot or financing curve.

See `benchmarks/american_input_sensitivity_*.csv` for the aggregate
results. For the fixed-forward screen, use
`--case .91474687142528 -100 --case .82936408285713 0 --case .744 100`
at 128×192.

A narrow spot scan at the higher rate finds agreement for all
40 currently convertible pairs in the escrowed model at +$0.746
on the 320×480 grid. That is still 40 of the 47 originally
paired quotes, and 32 of the original 35 usable pairs. It takes
a sub-cent spot perturbation to change the last conflict, so
precision at this boundary should not be interpreted economically.

The 640×960 check preserved both counts: at +$0.746 the escrowed
model had 40 compatible pairs; spot jump had 39 and its worst
converted-parity residual was $0.00051 per share. At +$0.75 both
had 39 compatible pairs and the larger residual was $0.00650.
Reproduce with `--space 640 --time 960 --case .746 100 --case .75 100`.
