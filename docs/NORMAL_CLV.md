# Normal collocating local volatility: European repricing

**Targeted QuantLib 1.44 port.** The implementation follows
[`NormalCLVModel`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/experimental/models/normalclvmodel.cpp):
collocate spot quantiles at standard-normal Gauss–Hermite nodes,
linearly interpolate the spot values across expiry dates, then evaluate
the global Lagrange polynomial in the standardized Gaussian state.
A tail probability optionally rescales the symmetric nodes, matching
QuantLib's `pMax` mapping. The smile adapter follows
[`GBSMRNDCalculator`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/utilities/gbsmrndcalculator.cpp),
including its centered relative 0.1% strike bump in the volatility
derivative. See [license and attribution](../licenses/quantlib-normal-clv.txt).

The **qf-equity integration** exposes the original uncorrected mapping
and directly integrates European payoffs under that map. It splits the
polynomial into monotone intervals, brackets strike crossings and
integrates moments against the normal density. It works with folded
maps too, without pretending that the result is a monotone quantile
function. Integrals exclude `|Z|>12`; the price result includes an
absolute omitted-tail bound, not a bound on floating-point roundoff
or error relative to a target smile.

## Use

```text
fpm run --profile release normal_clv_demo < fixtures/normal_clv_demo.txt
fpm test --profile release test_normal_clv
```

The demo uses a synthetic SSVI-shaped Black smile. Its input is:

1. `order number_of_pillars spot rate yield atm_vol skew_rho skew_phi upper_probability`
   (zero upper probability uses unscaled Hermite nodes).
2. Pillar expiries in days.
3. `valuation_expiry_days mapping_point_count option_count`.
4. One standardized Gaussian state per line, then one `side strike`
   per option line (1 call, -1 put).

The API is in `qf_normal_clv`:

- `normal_clv_nodes` gives the Gaussian coordinates in ascending order.
  Supply positive, strictly increasing spot quantiles at those coordinates
  with `make_normal_clv`, or use `make_normal_clv_smile` with a pure Black
  volatility callback and explicit strike brackets for each expiry. The
  callback must also cover the finite-difference bump. The builder
  rejects unsupported tails and sampled CDF violations; this is not
  an arbitrage certification for the input smile.
- `normal_clv_prepare` computes the polynomial once per requested
  expiry. Orders 2–16 are supported; dates must be increasing and the
  date range is not extrapolated (unlike upstream). `normal_clv_map`
  accepts a **standardized** Gaussian coordinate, not a raw OU state.
- `normal_clv_price` can price a strip elementally from the prepared
  slice. Do not use quoted-forward parity as if it were built in:
  payoff-integrated calls and puts obey parity using the **mapped** mean.
  `normal_clv_check` reports that mean, its difference from the supplied
  forward, and the probabilities of negative spot and negative slope
  in the Gaussian integration region. No correction or clipping of the
  map is applied.

## Findings

Eight panels provided 64 compiled QuantLib 1.44 mapping values.
The worst difference was 1.7e-10 in spot units. An independent SciPy
barycentric interpolant with adaptive payoff integration checked 120
European prices; the largest difference was under 4.3e-13 per share.

For the synthetic skewed $100-underlying smile at one year, worst
held-out premium differences against the input Black smile were about
0.320¢, 0.0163¢ and 0.000667¢ with 5, 9 and 13 nodes. At the 270-day
expiry between pillars, the 9-node tail-scaled case instead missed by
up to 9.43¢. More accurate collocation at the pillars does not ensure
accurate calendar interpolation. In a deliberately extreme flat
130%-volatility case, the 3-node polynomial produced negative spot
with 27.0% probability and had a $2.62 forward shortfall. It was
faithful to the upstream mapping, not a usable pricing fit.

**European slice fit does not imply risk-neutral dynamics.** Even exact
lognormal marginal maps (no collocation error), with 25% volatility,
zero carry, and a Gaussian OU kernel with mean-reversion speed 1, give
a conditional one-year mean of $128.52 from a six-month spot of
$140.20. `normal_clv_conditional_mean` calculates the conditional
polynomial mean for a supplied Gaussian correlation. It is a
diagnostic, not a martingale correction or a Bermudan pricer.

See [benchmark data](../benchmarks/normal_clv.json) and
[reproduction script](../tools/check_normal_clv.py). The optional
[QuantLib driver](../tools/normal_clv_quantlib.cpp) can be built with
`c++ -O2 -std=c++17 tools/normal_clv_quantlib.cpp -lQuantLib -o normal_clv_quantlib`.
QuantLib and SciPy are verification-only dependencies. Verification
was on Linux, not native Windows.
