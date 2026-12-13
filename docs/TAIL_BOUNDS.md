# Risk-neutral tail probability bounds

This is a **qf-equity extension**, not a QuantLib port. It uses only one
expiry's European vanilla call or put bid–ask quotes, a supplied forward
and a supplied discount factor. It does not fit a volatility model, assume a
density, interpolate between quoted strikes, or impose an upper limit on
the terminal price. It assumes the terminal underlying price is nonnegative.

`risk_neutral_tail_bounds` reports the lower and upper limits on
`Pr(S_T < threshold)` and the width in probability units. An atom exactly
at the threshold is **not** counted. Complementary bounds for
`Pr(S_T >= threshold)` are `1-upper` and `1-lower`. The probability is
under the expiry's forward measure (the usual risk-neutral measure for
deterministic rates), not a forecast of real-world frequency. All input
quotes must be for the same European exercise expiry and settlement; do
not feed in American premiums. A wide interval means these inputs alone
do not pin down the probability. No arbitrary midpoint estimate is made.

## Run

From the project directory:

```text
fpm run --profile release tail_probability -- fixtures/tail_probability_sparse.txt
fpm run --profile release tail_probability -- fixtures/tail_probability_dense.txt
```

Input is whitespace separated, with one header, then one row per quote,
then one line per threshold. For example:

```text
100 0.975 2 2
-1 90 3.40 3.45
 1 110 4.15 4.20
90
95
```

The header is `forward discount n_quotes n_thresholds`; each quote is
`side strike bid ask`, using `-1` for puts and `1` for calls. Inputs
are discounted market premiums in underlying price units, not implied
volatility or contracts multiplied by their contract size. Repeated
strikes, including calls and puts at the same strike, give separate
constraints. The forward and discount must be positive, strikes must
be positive, and `0 <= bid <= ask`. No more than 256 quote rows and
256 thresholds are supported in one CLI panel. The CLI returns CSV;
exit status 2 means at least one requested bound did not succeed. The
pure Fortran API accepts one threshold per call:

```fortran
use qf_equity, only: dp, qf_put, qf_call, qf_ok
use qf_tail_bounds, only: tail_quote, tail_bounds_result, risk_neutral_tail_bounds
type(tail_bounds_result) :: b

b = risk_neutral_tail_bounds(100._dp, 0.975_dp, 95._dp, &
    [tail_quote(qf_put, 90._dp, 3.40_dp, 3.45_dp), &
     tail_quote(qf_call, 110._dp, 4.15_dp, 4.20_dp)])
! Inspect b%lower, b%upper and b%width only if b%status == qf_ok.
```

Invalid inputs return `invalid`; jointly incompatible quotes and
forward return `outside_bounds`. In that case no range is reported
and quotes are not widened or repaired. `no_convergence` means the
numerical linear program did not verify. These are floating-point
bounds, not interval-arithmetic certificates: nearly contradictory
locked quotes or tiny probabilities at the solver tolerance can be
numerically indistinguishable from a boundary case. Do not interpret
digits at that scale.

## Why the program is finite

Use normalized terminal price `x = S_T / forward`, with total mass one
and mean one. Every price constraint is an expectation of a
piecewise-linear payoff; it must lie between the normalized bid and
ask. On each interval between the strikes and the threshold, its
probability mass and first moment preserve every payoff expectation.

The native linear program uses equivalent endpoint weights rather than
choosing a price grid. At the threshold it gives the approaching-from-below
limit its own column. Above the last knot it carries the first-moment
excess as a separate variable instead of truncating the stock price.
These two limit columns need checks: a positive mass at the knot
immediately below the threshold lets the limiting mass move below the
threshold while preserving each quoted expectation; a positive mass
at the uppermost knot lets its excess moment be carried by a finite
stock price. If one of those supporting masses is forced to zero, its
limit column is removed and feasibility is retested. Otherwise,
mixing with feasible laws with positive supporting masses makes any
limiting result approachable without changing quote constraints. An
endpoint is an infimum/supremum and need not be attained. For the broader
moment-bound formulation, see
[Bertsimas and Popescu (2002)](https://pubsonline.informs.org/doi/10.1287/opre.50.2.358.424);
the implementation here is a specialized single-expiry LP.

## Reference check

The bundled panels are synthetic, with a forward of 100, a discount of
0.975 and Black total volatility 0.20. For `S_T < 95` the known model
value is about 43.8%; the bounds do not use that volatility:

| Quotes | Lower | Upper |
| --- | ---: | ---: |
| 5 strikes, ±0.03 in price | 28.48% | 50.15% |
| 41 strikes, ±0.03 in price | 38.63% | 48.93% |
| 41 strikes, ±0.002 in price | 42.34% | 45.23% |

`tools/check_tail_bounds_scipy.py PATH_TO_TAIL_PROBABILITY` independently
formulates the linear programs with interval masses and first moments
and solves them using SciPy/HiGHS. It tests random Black and discrete
laws, cuts on and off quoted strikes, mixed call/put books, locked
quotes, atom conventions, and incompatible quotes. Python is only
needed for this independent verification, not for the Fortran tool.
