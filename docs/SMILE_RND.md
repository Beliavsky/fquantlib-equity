# Smile-implied terminal distributions

**Targeted QuantLib 1.44 port:** [`SmileSectionRNDCalculator`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/utilities/smilesectionrndcalculator.cpp).
For one European expiry on a positive unshifted underlying, it
extracts the small tail directly from OTM option-price slopes, walks
outward in log strike, and tabulates log-moneyness against the
normal quantile of the inferred CDF. A coarse search locates the
shape; a second pass places the nodes approximately uniformly in
normal-quantile space. The inverse map uses QuantLib's monotone
natural cubic construction. See [attribution](../licenses/quantlib-smile-rnd.txt).

## Use and guardrails

```text
fpm run --profile release smile_rnd_demo < fixtures/smile_rnd_demo.txt
fpm test --profile release test_smile_rnd
```

In `qf_smile_rnd`, pass a pure function `premium(side,k)` giving
**undiscounted** European option prices. `fit_smile_rnd` also takes
the forward, initial ATM **total** standard deviation, and explicit
low and high strike limits. The callback must cover the tiny
finite-difference bumps at the outer limits. To restrict estimates to
a quoted strike range, use limits inside that range and allow room
for the bumps. Successful interpolation is not a certificate for
the input smile: the code rejects sampled monotonicity reversals
rather than silently skipping those points and reports a fit status.

- `smile_rnd_range` returns the strike and probability endpoints of
  the fitted table. No extra mass is assigned to either endpoint.
- `smile_rnd_quantile` returns a **strike**, not the QuantLib
  log-strike. A query outside the fitted probability range has
  `qf_outside_bounds` and returns NaN by default. To get the nearest
  endpoint explicitly, use `allow_saturation=.true.` (the status
  still reports out of range).
- `smile_rnd_tail_quantile` takes the small tail probability
  directly. Use `qf_put` for the lower tail and `qf_call` for the
  upper tail; the latter avoids forming `1-p` for tiny upper tails.
  Likewise `smile_rnd_probability` returns CDF and survival and
  preserves the small number on its own side of the forward.
- `smile_rnd_density` returns the density **per unit of strike**,
  using QuantLib's finite-difference call-price stencil with a guard
  near zero. Multiply by strike for log-price density. It is a
  local numerical estimate, not an analytic derivative of the
  inverse interpolation. Negative finite-difference density is
  flagged rather than returned as positive mass.

The demo is synthetic. The header is
`mode F atm_stddev skew phi lo hi nodes n_std anchors strikes quantiles`.
Mode 0 is the input SSVI-shaped Black smile, mode 1 fits Kahale with
a Black right wing, and mode 2 uses its exponential right wing.
For modes 1 and 2 provide the increasing anchor strikes on one line.
Then supply the strikes for CDF/density, followed by `side probability`
for quantiles. A result on a fitted wing is model-dependent; the
strict-range result is not a model-free probability bound.

## Results

Across flat, skewed and wide-wing examples, 72 CDF/density points and
54 quantiles were tested. The independent analytic-smile CDF
difference stayed below 1.5e-10 and the strike quantile error below
1.7e-7. At tail probabilities of 0.1% or higher QuantLib quantiles
were within 3e-7 strike units. At the extreme probabilities (down
to 1e-8), native and upstream differed by up to $0.286 on the
wide-wing example; the native result was checked against independent
analytic-tail inversion there, rather than treating either table as
an exact reference.

A single synthetic $100-forward smile with observed strikes $90–$140
illustrates the effect of extrapolation. Its true 1% downside quantile
is $52.88; the two Kahale fits, which share their left wing, give $43.74.
The upper 0.1% strikes are $162.09 with a Black right wing and $163.21
with an exponential one. At $180, the corresponding exceedance
probabilities are 0.00433% and 0.00914%. Both fits are based on the same
six anchors. With the inverse table restricted to $90–$140, neither
1% downside nor 0.1% upside is reported as supported.

See [benchmark records](../benchmarks/smile_rnd.json), the [comparison
script](../tools/check_smile_rnd.py), and the optional [QuantLib C++
driver](../tools/smile_rnd_quantlib.cpp). Build the latter against
QuantLib 1.44 using
`c++ -O2 -std=c++17 tools/smile_rnd_quantlib.cpp -lQuantLib -o smile_rnd_quantlib`.
Neither SciPy nor QuantLib is needed to build the native project.
Verification used Linux; native Windows was not tested.
