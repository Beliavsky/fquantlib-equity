# European constant elasticity of variance (CEV)

`qf_cev` prices European plain-vanilla calls and puts. Both public pricing
functions are `pure elemental`, so a scalar market and an array of strikes
or option rights return an array of results.

```text
fpm run --profile release cev_demo
fpm test --profile release test_cev
```

## Driftless state: targeted QuantLib port

`cev_european(side, f0, strike, t, alpha, beta, discount)` ports the European
payoff formulas in QuantLib 1.41's `CEVCalculator`. It models a driftless
state with diffusion coefficient `alpha * F**beta` and discounts the
payoff separately, as QuantLib does. Where zero is reachable it is
absorbing. `beta` is the exponent on **absolute** volatility; instantaneous
percentage volatility is `alpha * F**(beta-1)`. In particular, `beta=1`
uses Black–76. `t=0` and `alpha=0` are evaluated without a distribution.

The result has `price`, `mass_at_zero` and `status`. For `beta>1`, this
is the direct expectation under the strict local martingale, not a
put–call parity price with the state substituted for its expected
terminal value. This convention matters in both validation and
financial interpretation.

## Equity spot with carry: qf-equity extension

`cev_spot_european(side, spot, strike, t, alpha, beta, r, q)` prices
the corresponding spot process with drift `(r-q)*S`, flat
continuously compounded interest rate `r` and dividend yield `q`.
It uses a deterministic rescaling and change in diffusion time, not just
substitution of today's forward in the driftless formula. This wrapper
is a qf-equity extension, not a QuantLib port. Fixed cash dividends and
early exercise are not part of either API.

With `b=r-q`, de-trending gives state `Y=exp(-b*t)*S` and equivalent
time `expm1(2*(beta-1)*b*t)/(2*(beta-1)*b)`, or `t` at zero denominator.
Use strike `K*exp(-b*t)` and discount `exp(-q*t)` on that transformed
payoff. The mass at zero is unchanged by this transform.

## Numerical range and verification

This release accepts `0 <= beta <= 2`. Near `beta=1`, or at very short
maturity or low volatility, transformed noncentralities can become very
large. If a Poisson mean exceeds 10 million, or the base gamma shape
exceeds 10 million, the driftless pricer returns `qf_ill_conditioned`
instead of guessing a price. The exact Black branch at `beta=1` is
separate. Extremely far out-of-the-money values are not guaranteed
relative accuracy. `qf_invalid` denotes invalid inputs.

The Boost probability library is not required. The Fortran implementation
sums the noncentral chi-square mixture from the Poisson mode and evaluates
the two tails directly. The checked-in fixture covers 586 QuantLib 1.41
prices, both rights, rates of both signs and elasticities below and above
one. An independent Poisson/gamma calculation validates the spot carry
strip, an absorbing-zero case, a Poisson mean of 20,000, and the
strict-local-martingale case where ordinary parity gives the wrong answer.

To regenerate the driftless CSV oracle with the optional QuantLib Python
package: `python tools/generate_quantlib_cev_fixture.py`.
