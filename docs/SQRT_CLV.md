# Square-root collocating local volatility

**Targeted QuantLib 1.44 port:** [`SquareRootCLVModel`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/experimental/models/squarerootclvmodel.cpp).
The kernel is a noncentral chi-square law. Fit the target smile's spot
quantiles at Gaussian quadrature nodes for that law, then use a
Lagrange polynomial to map the raw kernel to spot. Between pillars,
linearly interpolate the **mapped spots at the same raw kernel state**,
as upstream does. This differs from Normal CLV's interpolation at a
standardized Gaussian state. The optional probability clipping uses
the correct affine endpoint anchoring; in a compiled unmodified
QuantLib example, clipping to 0.20 and 0.90 gave actual probabilities
0.06166 and 0.86978. See [attribution](../licenses/quantlib-sqrt-clv.txt).

The native implementation forms the quadrature recurrence from centered,
scaled noncentral chi-square moments and solves its tridiagonal
eigenvalue problem using Sturm bisection. It reuses the project's Black
smile CDF and Poisson–gamma probabilities. The fit supports orders 2–9
and continuous CIR kernels with degrees of freedom 1–100 and
noncentrality at most 120 at the fitted or queried dates. It reports
failure rather than changing the kernel to accept very short maturities,
large noncentrality, or an unresolved smile. No expiry extrapolation.

### Use

```text
fpm run --profile release sqrt_clv_demo < fixtures/sqrt_clv_demo.txt
fpm test --profile release test_sqrt_clv
```

The `qf_sqrt_clv` API includes `sqrt_clv_nodes`, a pure
`fit_sqrt_clv` with a Black-volatility callback and explicit strike
brackets, `prepare_sqrt_clv` for a particular expiry, and elemental
mapping, European pricing and diagnostics. The mapping input is the
**raw noncentral chi-square coordinate**. A CIR draw in original units
needs division by `sigma**2*(1-exp(-kappa*t))/(4*kappa)` first.
Using the raw coordinate deliberately follows QuantLib; the interface
does not make claims about martingale dynamics.

European prices integrate the polynomial payoff against the kernel.
The routine partitions at strike crossings, then uses gamma-mixture
moments on each payoff interval. It reports a bound on the polynomial
integral past the state cutoff, not a bound on numerical cancellation
or the model's error relative to the input smile. Diagnostics give the
mapped mean versus the supplied forward, probability of negative
spot, and probability of negative slope. No positivity clipping,
forward renormalization, or early-exercise pricing is applied.

The CLI uses a synthetic skewed or flat Black smile. Its header is
`order pillars spot rate yield atm_vol skew phi kappa theta sigma x0 pmin pmax`.
Use zeros for no clipping. Supply pillar day counts, then
`query_day mapping_rows option_rows`, one raw kernel state per mapping
row and one `side strike` per option row.

### What changed versus Normal CLV?

Seventy compiled QuantLib mapping values matched within 1.3e-8 spot
units across seven panels. The 105 independent SciPy payoff integrations
matched within 4.9e-10 per share. A closed-form central chi-square
test also checks the Gaussian quadrature nodes, and a probability
clipping regression checks both endpoints.

- In the highly artificial 130%-volatility **three-node** stress,
  square-root CLV removed the 27.0% negative-spot mass seen in
  Normal CLV. But the probability of a negative slope went from
  14.2% to 34.8%. A positive kernel does not make its polynomial
  a monotone quantile map.
- On the ordinary one-year skewed smile with seven nodes, the worst
  premium discrepancy from the input smile was $0.515 versus
  $0.00095 for Normal CLV. The square-root mapping's implied forward
  was about $0.295 above the target. The same square-root kernel did
  not offer a general improvement on these synthetic panels.

These are configuration-specific tests, not a statement that one
kernel dominates all possible calibrations. Neither kernel is an independently verified
substitute for a risk-neutral joint model. This port is
for European diagnostics, not Bermudan or American exercise.

See [benchmark data](../benchmarks/sqrt_clv.json) and the
[reproducer](../tools/check_sqrt_clv.py). Compile its optional reference
driver against QuantLib 1.44 with
`c++ -O2 -std=c++17 tools/sqrt_clv_quantlib.cpp -lQuantLib -o sqrt_clv_quantlib`.
SciPy and QuantLib are reference-only dependencies. Verification used
Linux, not native Windows.
