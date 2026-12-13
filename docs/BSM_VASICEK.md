# Black–Scholes with Vasicek rates

This is a targeted Fortran port of QuantLib 1.44's
[`AnalyticBlackVasicekEngine`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/analyticeuropeanvasicekengine.cpp).
It prices European vanilla calls and puts with constant equity volatility,
Vasicek short rates, and stock–rate correlation. This is not a fitted term
structure: the initial discount curve is the one implied by the Vasicek
parameters. For a supplied initial funding curve use the Hull–White API.

## Use

```text
fpm run --profile release bsm_vasicek_strip < fixtures/bsm_vasicek_strip.txt
```

The first input line is `spot T q r0 a b rate_vol equity_vol rho lambda count`.
Time is in years; rates and volatilities are decimals and `q` is a continuous
dividend yield. Each of the following `count` lines is `side strike` (`1` call,
`-1` put). The output includes price, the expiry discount, the equity forward,
total forward log variance and its equity, rates and cross components.

Fortran module `qf_bsm_vasicek` exposes:
- `vasicek_bond(t,p)`: pure elemental, returns the discount bond and the mean and
  variance of the integrated short rate.
- `bsm_vasicek_price(side,spot,strike,t,q,p)`: pure elemental, flat yield.
- `bsm_vasicek_discount_price(side,spot,strike,t,dividend_discount,p)`: pure
  elemental, when the expiry dividend discount factor is already known.
- `bsm_vasicek_price_strip(side,spot,strike,t,q,p,out)`: pure; shares the
  bond and variance work across strikes and sides for one expiry.

The optional-at-construction parameter `lambda` defaults to zero.
Using QuantLib's sign convention, under the pricing measure the drift is
`a*(b-r)+lambda*rate_vol`. If `b` already denotes the risk-neutral long-run rate,
leave `lambda=0`. Negative short rates and dividend yields are supported.
There is no American exercise, discrete cash dividend, or time-dependent
equity volatility in this port.

## Calculation

Let `B(u)=(1-exp(-a*u))/a`, or `u` at `a=0`.
The integrated rate has mean
`r0*T + (a*(b-r0)+lambda*rate_vol)*integral(B)`
and variance `rate_vol**2*integral(B**2)`. The expiry discount is
`exp(-mean+variance/2)`. Black pricing uses that discount, a forward of
`spot*dividend_discount/discount`, and total variance
`integral(equity_vol**2 + 2*rho*equity_vol*rate_vol*B + rate_vol**2*B**2)`.
The code uses exact integrated kernels with a small-reversion series rather
than a numerical Simpson rule. The centered variance expression remains
nonnegative for correlation −1, including near cancellation.

The QuantLib 1.44 pricer does not apply its dividend curve. Continuous dividend
yield support is an explicit qf-equity addition. To use it as an oracle, the
C++ harness sets its input equity spot to the prepaid forward
`spot*exp(-q*T)` and uses zero yield, which preserves both payoff scale and
forward variance exactly.

## Verification

648 prices agreed with independent SciPy quadrature to within 4.3e-14 per share
and 504 with the compiled QuantLib 1.44 engine to within 0.000018 per share;
the largest bond gap was 2.3e-16. The compiled reference uses a Simpson
integrator at its built-in tolerance, so it need not agree at roundoff.
Native tests cover parity, near-zero mean reversion, deterministic rates and
payoff, signed correlation and exact equality with Hull–White to rounding
when both are given the same discount and rate kernel.

With the supplied seven-year example's inputs and the same discount bond,
the 100-strike call costs 24.49554 at correlation −0.6 and 28.40614 at +0.6.
This is a synthetic example that isolates the stock–rate correlation effect.

Reproduce the SciPy run with `tools/check_bsm_vasicek.py FORTRAN_EXE`.
To add the compiled v1.44 comparison, compile
`tools/quantlib_vasicek_reference.cpp` against QuantLib 1.44 headers and library,
then pass `--quantlib CPP_EXE`; the C++ oracle is not part of the FPM build.
The archived results are in `benchmarks/bsm_vasicek.json`.
