# Bates Bermudan Monte Carlo

This is a **qf-equity extension**, not a new QuantLib port. It combines
the [Bates compensated jump kernel](BATES_MC.md) with the
[Heston Bermudan regression and simulation](HESTON_BERMUDAN_MC.md).

See [dated Monte Carlo curves](STOCHASTIC_VOL_MC_CURVES.md) for nonflat rate and yield inputs.

```sh
fpm run --profile release --target bates_bermudan -- P 100 100 1 .065 .005 .032 1.4 .045 .55 -.72 .8 -.14 .23 .23 .50 .74 --cash=.20:8 --cash=.50:6
```

Inputs are side, spot, strike, expiry in years, the flat continuously
compounded rate and dividend yield, Heston parameters (initial variance,
mean reversion, long-run variance, vol-of-vol, correlation), Bates
parameters (annual jump intensity, mean log jump, and log jump standard
deviation), and any early-exercise dates as increasing year fractions
strictly before expiry. Expiry is automatic. An initial time of zero is
allowed. Omit all dates for European exercise. The options
`--train=N`, `--price=N`, `--steps=N`, and `--seed=N` default to
32,768 training paths, 65,536 pricing paths, 64 nominal steps, seed 42.
`--refine` runs a second fit and price with twice the requested diffusion
steps and an independent seed, reporting the change and its conditional
sampling error.

Fortran callers can use the pure elemental
`qf_bates_lsm:bates_bermudan_mc` with `heston_parameters`, `bates_jumps`
and an optional `exercise_schedule`. Supply a `cash_dividends` schedule via
`dividends=` and choose `exercise_before_cash=.true.` if needed. The CLI
accepts one `--cash=TIME:AMOUNT` argument per dividend, with increasing
times strictly after valuation and before expiry. Default exercise is
after the cash drop; `--exercise-before-cash` instead uses the pre-drop
spot for the payoff. In either case, continuation uses the post-drop spot
with unchanged variance. With jumps disabled it returns the
same diagnostics and price as the Heston Bermudan engine. Without
early-exercise opportunities or cash dividends it calls the European
Bates engine directly. With cash but no early exercise it simulates
the cash schedule and still does not train a policy.

The diffusion grid hits every exercise date and nonzero cash date.
Between consecutive events the number of jumps is Poisson with mean intensity times the
interval length. Conditional on the count, their total log jump is
normal, with the risk-neutral drift correction applied even when there
are no jumps. We sample that aggregate only once per interval, after
simulating its Heston diffusion and **before subtracting any cash**.
A cash-only date splits the interval too. A multiplicative jump and a
fixed cash subtraction do not commute. Since jumps multiply spot, are
independent of variance, and nothing observes spot inside the interval,
this is equivalent in law to drawing jumps on every diffusion step.
When variance is deterministic the full interval uses one exact
diffusion step. Independent jump counter domains are reserved for the
training and held-out pricing passes. Adding jumps does not consume any
of the Heston diffusion draws.

The exercise policy regresses the discounted continuation payoff on
spot and variance (quadratic with interaction) on in-the-money
training paths. It is then applied to independent paths. The resulting
error bar describes sampling uncertainty for the fitted policy, not
the total error from the policy approximation or diffusion time grid.
A small error bar is not an accuracy guarantee. Prices are per share.
After a cash drop absorbs spot at zero the process stays at zero, and
the remaining optimal exercise time in that state is known exactly.

Continuous early exercise and jumps correlated with variance are not
supported by this engine. Jump-law
bounds are the same as the European Bates Monte Carlo engine. The
exercise-date simulation returns failure rather than dropping a path
that exceeds its log-spot or variance limits.

## Verification

`test_bates_lsm` checks the Heston and European limits, input
validation, independence of the held-out draws from the training path
count, and a pure jump case with independent Poisson sums on the two
intervals. It also compares three stochastic-variance cases with
two resolutions of the scheduled-exercise Bates finite-difference
pricer. `tools/test_bates_bermudan_cli.py BATES_BERMUDAN HESTON_BERMUDAN
BATES_EUROPEAN_MC` checks both CLI limits, refinement, and input handling
using Python's standard library.

In the pure-jump case the independent one-date value was 8.53150 and
Monte Carlo returned 8.54495 (SE 0.03733); the probability of early
exercise was 12.19% in the oracle and 12.26% in simulation. Across the
three stochastic-variance grid comparisons, the price shortfalls were
0.07439, 0.21639 and 0.02885 per share. The second case illustrates why
the Monte Carlo sampling SE is not a bound on policy and grid error.
Two independent repeats of that case with 65,536 training paths and
262,144 pricing paths gave prices 10.07200 and 10.11150 (SE about
0.0395 each), versus 10.14230 on the finer grid.


`test_bates_lsm_cash` independently sums Poisson counts for a pure-jump
contract with cash at 0.20 and 0.50, decisions at 0.35 and 0.50 and expiry
at 0.75. One jump before the first cash drop rather than after moves
spot at 0.35 from 76.04575 to 73.96465. The expiry-only put is 13.98550;
incorrectly moving the first cash drop across an interval of jumps while
preserving the no-jump stock changes the put to 14.25792. The call alone
cannot reliably reveal this ordering error. The benchmark also checks
Bermudan calls and puts under both exercise conventions, and compares
two stochastic-variance cash-dividend cases with the Bates grid.

In the 262,144-path benchmark, the pre-drop call was 3.44136 versus
3.44122 by exact summation; the post-drop call was 3.12492 versus
3.12350. The post-drop put was 14.32276 versus 14.33892. With 524,288
paths, moving the first dividend in the expiry-only put increased its
price by 0.28264 per share, versus 0.27242 by exact summation. The two
stochastic-variance comparisons differed from the grid by 0.02381
and 0.07448 per share.
