# ZABR short-maturity European smile

This is a **targeted QuantLib 1.44 port** of the short-maturity lognormal and
normal flavors of [ZabrModel](https://github.com/lballabio/QuantLib/blob/v1.44/ql/termstructures/volatility/zabr.cpp#L285-L353).
It follows the Andreasen–Huge ZABR short-expiry expansion, not a new pricing
model invented by qf-equity. QuantLib's one-dimensional local-volatility
projection and two-dimensional full finite-difference engine are reference
tools here, **not** included as native ZABR solvers. Attribution:
[licenses/quantlib-zabr.txt](../licenses/quantlib-zabr.txt).

## Model and implementation

For forward `F` and volatility factor `a`, ZABR has
`dF = a * F^beta * dW1` and
`da = nu * a0^(1-gamma) * a^gamma * dW2`,
with instantaneous Brownian correlation `rho`.
The input `alpha` is `a0`; `nu` is the relative initial
vol-of-vol and `gamma` controls its state dependence.
At `gamma=1` the dynamics are SABR. This gives the **leading SABR**
distance formula, not Hagan's finite-expiry time correction, the
Doust no-arbitrage smile, or an exact European SABR price.

The native algorithm removes the alpha scaling from QuantLib's distance
ODE, uses a stable analytic SABR distance at gamma one, and uses adaptive
step-doubled RK4 otherwise. A series protects the ATM and small-nu limits.
If the real positive derivative branch is not resolved, it returns
a no-convergence status rather than substituting a premium. The same
signed distance yields the two leading implied-volatility smiles:
one in normal volatility and one in Black volatility. Applying the normal
formula and the Black formula gives two different approximations at
finite expiry. Neither is guaranteed arbitrage-free. In particular
the volatility outputs of this leading expansion do not depend on
maturity by themselves; maturity enters the price through total volatility.

Scope: positive forwards and strikes (not the signed Brent spread),
`0 <= beta <= 1`, nonnegative `nu` and `gamma`, and nonsingular
correlation. The native numerical guardrails admit gamma through 4,
nu through 20, ATM lognormal vol from 1e−6 to 10, up to 30 years for
the pricing API, and reject extremely distant strikes. These are numerical
bounds, not statements that a short-time expansion is accurate at those
limits. No exercise schedule, discrete dividends, or smile calibration
API is provided. The benchmark's fits are test code only.

## Use

```fortran
use qf_equity, only: dp, qf_call
use qf_zabr, only: zabr_parameters, zabr_price_result, zabr_european_price, zabr_lognormal
type(zabr_parameters) :: model
type(zabr_price_result) :: quote
model = zabr_parameters(0.7962143411069947_dp, 0.7_dp, 0.4_dp, -0.55_dp, 0.8_dp)
quote = zabr_european_price(qf_call, 100._dp, 90._dp, .082_dp, .997_dp, model, zabr_lognormal)
! Inspect quote%status before using quote%price.
```

`zabr_short_smile(forward,strike,model)` returns the distance and two
volatilities without pricing. Both interfaces are pure elemental, so
calls/puts and strikes can be array inputs. Use `zabr_normal` for
Bachelier pricing; resulting normal vols are in forward price units
per square root of year, not percentages. Black vols are decimal. Alpha
scales as forward-units to the power `1-beta`; on changing units, scale
it accordingly and leave the standardized `nu` unchanged.

```sh
fpm run --profile release zabr_european < fixtures/zabr_demo.txt
fpm test --profile release test_zabr
python tools/check_zabr.py /path/to/zabr_european --sabr /path/to/sabr_vanilla
```

CLI rows: side (+1/-1), forward, strike, years, discount factor, alpha,
beta, nu, rho, gamma. Output includes both volatility conventions, both
prices, and computation statuses. Python validation requires NumPy,
SciPy and QuantLib 1.44; the native build needs none of them.

## Numerical evidence

Across 2,016 price inputs, max deviations from the corresponding QuantLib
short-maturity prices were 2.30e−8 (lognormal) and 2.36e−8 (normal) in
the panel's price units. An independent high-accuracy DOP853 integration
matched the native lognormal volatility to 3.47e−14 in 252 checks.

The full-FD experiment prices six synthetic smiles (30 and 90 days,
gamma .6, 1, and 1.4; normalized forward 1), then rescales errors to
a $100 forward. Unfitted asymptotic prices differ from the QuantLib
full-FD premiums by up to **3.16¢ per $100**. On each panel, with beta
fixed, both short-time methods fit alpha/nu/rho on seven inner strikes
and are evaluated on six held-out wings. One fit fixes gamma at the
generating value (an oracle choice); the baseline fixes gamma at one.
The modified exponent helps on the gamma 1.4 panels and does not help
on these gamma .6 panels. This neither estimates gamma from market
quotes nor validates a general improvement over SABR. The comparison
is versus the gamma-one short-time approximation, not a calibrated
full-SABR PDE or the Hagan smile. Some 30-day fits reach the nu bound.
QuantLib's default ZABR full-FD mesh is coarse and uses its own
boundaries, so small differences should not be overinterpreted.
See [benchmarks/zabr.json](../benchmarks/zabr.json) for exact results.

At gamma one the native forward SABR finite-difference solver is an
independent check on this coarse reference. In ten 30- and 90-day cases,
the two native SABR grids agreed within **$0.000123 per $100 forward**,
but QuantLib's ZABR full-FD defaults differed from the finer native
results by up to **$0.03299 per $100 forward**. Those grid and boundary
differences can be larger than the held-out improvement above. The
reported FD differences are model-to-reference differences, not the
error of the approximation against an exact price. A refined FD
benchmark for gamma other than one would be needed to identify a
reliable wing-fit improvement.

Focused checked/optimized tests verified on Linux. No native Windows test.
