# Bates Monte Carlo for European equity options

For scheduled exercise or fixed cash dividends see [Bates Bermudan Monte Carlo](BATES_BERMUDAN_MC.md).
See [dated Monte Carlo curves](STOCHASTIC_VOL_MC_CURVES.md) for nonflat rate and yield inputs.
This is a **targeted QuantLib port** of the compensated lognormal jump
factor in [QuantLib 1.41 BatesProcess::evolve](https://github.com/lballabio/QuantLib/blob/v1.41/ql/processes/batesprocess.cpp#L40).
See [the third-party notice](../licenses/quantlib-bates-mc.txt).
The European terminal aggregation, random streams, and diagnostics
are qf-equity code. Heston diffusion uses the existing
[QE-martingale engine](HESTON_MC.md).

```sh
fpm run --profile release --target bates_mc_vanilla -- C 100 100 .8 .03 .015 .032 1.4 .045 .55 -.72 .8 -.14 .23 --paths=131072 --steps=64
```

Arguments are side (C/P), spot, strike, years, continuously compounded
rate and dividend yield, initial variance, mean reversion, long-run
variance, vol-of-vol, spot/variance correlation, annual jump intensity,
mean log jump, and standard deviation of log jump. The optional path
count, step count and seed default to 65,536, 64 and 42. Prices are per
share. Fortran callers can use `qf_bates_mc:bates_european_mc` with
`heston_parameters` and `bates_jumps` records. This function and
`bates_log_jump` are pure elemental.

For maturity T, let N be Poisson with mean lambda*T and Z be an independent
standard normal. The terminal log spot receives

```text
N*log_mean + sqrt(N)*log_stddev*Z
    - lambda*T*(exp(log_mean + log_stddev**2/2) - 1)
```

The last term applies **even when no jump occurred**. With constant jump
parameters and no intermediate payoff or spot jump event, the sum of all
jumps has this same distribution. Drawing it once per path removes the
need for jump draws at each diffusion step. Separate Philox counter
domains keep the Poisson count and aggregate normal independent of the
Heston draws. This reproduces the jump law, not QuantLib's random stream.
Zero intensity or identically unit jump sizes exactly reproduce Heston.
When diffusion variance is deterministic and jumps are active, its
integrated variance is simulated in one step; the jumps still require
sampling. At expiry, no paths are needed.

Output is the same CSV as the Heston driver: price, sampling error and
nominal 95% interval, spot/forward mean (should be 1) and standard error,
terminal variance and mixed moments, paths, effective diffusion steps,
branch counts, and positive payoff count. Error bars do not include
diffusion time-discretization bias. Rare jumps and rare payoffs may
require many paths; in particular, zero observed payoffs do not imply
a zero option price.

Scope is European exercise, flat or dated rates/yields, and constant
normal log jump parameters. No early exercise, discrete cash dividends,
or jumps correlated with variance are supported here. See the
[analytic Bates engine](BATES.md) for a faster European vanilla price.
Jump bounds match that engine: lambda in [0,100], |log_mean| <= 2,
log_stddev in [0,2], Poisson mean at most 80, and exponentially tilted
Poisson mean at most 300. Heston market and simulation bounds also apply.
A numeric failure returns a status rather than dropping a failed path.

## Verification

`test_bates_mc` checks two conditional multipliers from the QuantLib
formula, the no-jump reductions, that terminal variance statistics are
unchanged when jumps are switched on, the stock martingale, sample
put-call parity, six prices against the analytic Bates engine, and two
independent Poisson/Black mixtures. One mixture has zero diffusion
variance and 70 expected jumps, testing the high-count Poisson tail.

`tools/test_bates_mc_cli.py BATES_EXE HESTON_EXE` compares the CLI
outputs byte for byte in the no-jump cases and checks six two-year
prices against the included QuantLib 1.41 analytic price fixture.
This check uses only Python's standard library.
