# Merton European jump-diffusion

**Targeted QuantLib 1.44 port** of the [Merton JumpDiffusionEngine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/jumpdiffusionengine.cpp).
The shared-strike summation and alternative tail stopping rule are
qf-equity numerical adaptations. See
[license attribution](../licenses/quantlib-merton.txt).

## What it prices

The asset follows a continuous Black–Scholes diffusion plus independent
Poisson jumps whose **log size** is normal. The diffusion volatility,
annual intensity, log-jump mean and log-jump standard deviation are model
inputs. The risk-neutral drift subtracts
`intensity * (exp(log_mean + log_stddev**2/2) - 1)`.
The inputs use years, flat continuously compounded rates and continuous
dividend yield. It prices European vanilla options, not American exercise
or fixed cash dividends.

Fortran: `qf_merton:merton_european(side,s,k,t,r,q,model[,tolerance])`,
where `model` is `merton_parameters(volatility,intensity,log_mean,log_stddev)`.
The scalar call is pure elemental. For aligned side and strike arrays,
call pure `merton_strip(side,s,k,t,r,q,model,out[,tolerance])`.
The output record contains price, spot delta and gamma, diffusion-vol vega,
calendar theta (`−dV/dT`, per year), rate rho, dividend-yield rho,
an omitted premium bound, term count and price status. Greeks use absolute
unit bumps, not percentage-point or 1-day units. At expiry or an atomic
payoff kink, potentially undefined Greeks are not reported.

## Why the stopping rule differs

Conditional on jump count, the European payoff has a Black formula.
The stock term uses Poisson mean `lambda*T*E[J]` and the strike term
uses `lambda*T`. The native summation starts and stops using both
tails, independently of the strike or the size of the current Black
term. Chernoff tail probability bounds on each Poisson distribution
give the reported **omitted premium bound**, not a bound on floating
point error or on omitted Greek terms. Tolerance is a tail probability
target (default 1e−15). An upper limit of 40,000 on either Poisson mean
and 15,000 common terms returns no convergence rather than overstating
accuracy. The routine can sum around a large mode without starting
from an underflowed zero-count weight.

In the pinned QuantLib engine, the stopping criterion can declare
convergence after an almost zero first contribution, before the
one-jump term has been evaluated. For example, for the synthetic
30-day strike-75 put with S=100, r=−0.8%, q=3.5%, diffusion vol 12%,
annual intensity 2.2, log jump mean −.34, and log jump SD .10,
unmodified QuantLib returns zero. Direct Merton and an independent
Poisson calculation both return **$0.7976988902 per share**.
This is a truncation difference, not a different jump model.

## Run and validate

```sh
fpm run --profile release merton_strip_prices < fixtures/merton_demo.txt
fpm test --profile release test_merton
```

CLI header:
`rows reps method spot T rate yield diffusion_vol intensity log_mean log_sd`;
then `side strike` per row, 1 for call and -1 for put.
Method 0 is Merton plus Greeks; method 1 is constant-variance Bates
for benchmarking price only. CPU time per strip excludes I/O.

Use [tools/merton_quantlib.cpp](../tools/merton_quantlib.cpp) with
QuantLib 1.44 headers and library to build an independent comparison CLI,
for example with `c++ -O2 merton_quantlib.cpp -lQuantLib -o merton_quantlib`
when headers and library are installed system-wide. Then run
`python tools/check_merton.py /path/to/merton_strip_prices /path/to/merton_quantlib`.
Python verification uses SciPy/NumPy, not required for native Fortran builds.

The study covers 1,008 European contracts. All native prices matched
independent Poisson sums within $4.3e−14 in the regular panel, and another
42 high-intensity contracts within $3.6e−11. Unmodified QuantLib matched
prices and six Greeks on 960 rows; on the 48 premature truncation cases,
finite differences of the independent sums confirmed the native Greeks
(with maximum absolute discrepancy below 1.3e−10).

As a separate check, a temporary C++ reference build forced QuantLib
to evaluate at least 24 terms while keeping the rest of its engine
unchanged. That one change made all 1,008 rows agree, maximum
5.8e−13 in price and 5.3e−12 across all reported fields. To reproduce
this diagnostic, build the reference CLI with a local copy of the
pinned `jumpdiffusionengine.cpp` and replace the loop's
`i < Size(lambda*t)` safeguard with
`i < std::max<Size>(Size(lambda*t), 24)`; pass its executable as
`--quantlib-force24`. This isolated check is not a suggestion to use
a fixed 24-term minimum as a general tail policy.

## Native strip timings

Linux on synthetic $100 spot strips. Both methods agree within
2.1e−9/share in these timings. The Merton column prices and computes all
six Greeks; the Bates column produces prices only. Method-specific setup
and truncation are included. Timings are illustrative, not a universal speedup.

| Panel | 202-price Merton + Greeks | 202-price Bates prices |
| --- | ---: | ---: |
| 7 days, λ=1.8 | 0.048 ms | 0.071 ms |
| 365 days, λ=1.8 | 0.141 ms | 0.117 ms |
| 365 days, λ=11.0 | 0.397 ms | 0.460 ms |

A separate 7-day synthetic strip matches Black–Scholes to the ATM
call ($1.5462) and illustrates the difference away from the money:
the strike-90 put is $0.2583 under Merton versus $0.0030 under the
ATM-matched Black–Scholes model. This is a model sensitivity example,
not historical data or evidence of a trading edge.

Full reproducible results: [benchmarks/merton.json](../benchmarks/merton.json).
Focused Linux verification passed; Windows has not been tested natively.
