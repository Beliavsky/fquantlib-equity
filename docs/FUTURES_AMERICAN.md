# American exercise for lognormal futures options

This **qf-equity extension** uses the existing finite-difference obstacle
solver with zero futures carry, not another translation of the QuantLib
engine. It is for **premium-style** options with continuous American
exercise and deterministic flat funding. The dated input record is the
same as in [European Black–76](FUTURES_BLACK76.md).

```sh
fpm run --profile release futures_american < fixtures/futures_american.txt
```

The lognormal underlying is the quoted futures price. It drifts at zero;
the continuously compounded rate derived from the option expiry discount
still discounts continuation. Internally this is obtained by setting the
Black–Scholes solver's funding and yield rates equal and using TR-BDF2.
At each rollback the exercise value is the positive part of the
call or put payoff evaluated at the futures quote. The exercise period
starts at valuation; no business-day, delay, holiday, or clearing-ledger
rules are applied. Futures delivery month determines which quote to supply
and must not precede option expiry. It does not determine option tenor.

For a futures martingale and flat nonpositive rates, waiting to expiry is
optimal: the convex payoff is a submartingale and the discount from an
intermediate time to expiry is at least one. The API uses the analytic
European value in that case. At zero volatility with positive rates,
exercise is optimal immediately when in the money. These limits avoid
numerical grid noise. The distinction depends on the shape of the funding
curve; only flat funding is modeled here.

`qf_futures_american::american_futures_option(market,side,strike,volatility,space_steps,time_steps)`
is pure elemental. `american_futures_strip(market,side,strike,volatility,space_steps,time_steps,out)`
uses aligned per-leg arrays and returns American price, the analytic
European price, the difference, and futures delta and gamma. For each strip,
one common mesh is used; options with identical volatility on a block reuse
an operator. Strike and futures price must be strictly positive. Volatility
is annualized decimal. The price is in underlying quote units, and no
contract multiplier is applied. The American-minus-European difference
is not clamped; near zero, inspect grid refinement before interpreting sign.

The CLI takes a case count and then each header as
`valuation_date option_expiry futures_maturity futures_price expiry_discount margining nlegs nx nt`,
followed by rows `side strike volatility`. Margining must be 1; a
daily-margined quote (2) is rejected rather than priced as an upfront
premium. Space steps must be even. At expiry the quote is treated as
the fixing (intrinsic with status 7); after expiry no fixing is inferred.
Invalid inputs are status 1; the grid can separately report resolution
or convergence failures. Status 0 is not an error bound.

## Verification

`python tools/check_futures_american.py EXECUTABLE OUTPUT.json` checks
the native FD strip against [QuantLib 1.44's finite-difference engine](https://github.com/lballabio/QuantLib/blob/v1.44/ql/pricingengines/vanilla/fdblackscholesvanillaengine.hpp)
with a BlackProcess, and against an independent fine CRR tree with
probability chosen so the futures price is exactly driftless. QuantLib
and NumPy are reference-only. See `benchmarks/futures_american.json`.

On the synthetic 270-option panel the maximum difference versus QuantLib
is 0.000892 per quote unit. Against 12 independent 8,192-step CRR prices,
refining the FD grid reduced the maximum difference from 0.00220 to
0.000175; the lattice itself is also approximate. The smallest raw
American-minus-European premium on the full panel was -3.3e-8, a
numerical residual rather than a negative value of the exercise right.
At futures 100, 20% volatility and 5% funding, the one-year ATM call and
put each gain about 0.08546; the 85-strike call and the 115-strike put
gain 0.33892 and 0.32729, respectively.
