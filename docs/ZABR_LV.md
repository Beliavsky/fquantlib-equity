# One-dimensional ZABR local-volatility pricing

**Targeted QuantLib 1.44 port:** [`ZabrModel::fdPrice`](https://github.com/lballabio/QuantLib/blob/v1.44/ql/termstructures/volatility/zabr.cpp)
and the associated [one-dimensional forward operator](https://github.com/lballabio/QuantLib/blob/v1.44/ql/experimental/finitedifferences/fdmdupire1dop.cpp).
This reduces the stochastic-volatility model to a strike-dependent but
time-homogeneous diffusion. It is an approximation to the full two-factor
PDE, not an exact Dupire projection of the full smile at all maturities.
See [attribution and license](../licenses/quantlib-zabr-lv.txt).

The diffusion uses the reciprocal slope of the ZABR distance function.
The scalar `qf_zabr::zabr_local_normal_vol` returns an **absolute**
diffusion coefficient (underlying price units per square root year),
not a Black volatility. For gamma=1 the slope is analytic; otherwise
the port reuses the existing ZABR ODE. The forward PDE rolls undiscounted
calls in strike from `max(F-K,0)`. It uses five backward Euler steps
followed by one-direction Douglas (Crank–Nicolson) steps. The calculation
uses one tridiagonal rollback for the entire strike strip, then converts
puts by parity and applies the supplied discount factor.

## Use and limits

```text
fpm run --profile release zabr_lv_european < fixtures/zabr_lv_demo.txt
fpm test --profile release test_zabr_lv
```

The pure `qf_zabr_lv::zabr_lv_strip` accepts unsorted rows, both calls
and puts, and optional node and time-step limits. The elemental
`zabr_lv_price` runs the same method on a one-row strip. Because the
domain depends on the extreme strikes, a scalar and a strip can have
slightly different grid error. Invalid rows are isolated.

- `reference_grid=.true.` uses the original QuantLib bounds, Hyman-filtered
  natural cubic, 500 nodes and `ceil(24*T)` CN steps (unless overridden).
  This is for reproducing upstream, whose bounds depend on market units.
- The native default is scale-invariant: 801 nodes, at least 120 CN steps,
  and `domain_sd=6`. Within its resolved strike grid, piecewise linear
  interpolation preserves convexity and monotonicity up to the stated
  slope tolerance. A grid failing its slope checks is returned as
  nonconvergent rather than silently repaired. The width factor is a
  computational heuristic, not a calibrated probability cutoff.
- This port covers positive forwards, European exercise, gamma in
  [0.25, 1.5], beta in [0, 1], t up to ten years, and strike/forward ratios
  in [0.015, 8]. Stochastic cases require `|rho|<0.999` and both initial
  implied standard deviation and vol-of-vol times sqrt(T) at most 1.5.
  Out-of-range or nonconvergent calculations do not substitute an
  approximation without telling the caller. Zero vol-of-vol uses the
  analytic CEV limit. The original short and full PDE APIs are unchanged.

CLI input header:
`F T discount alpha beta nu rho gamma nx nt reference domain rows repeats`.
Follow with one `side strike` pair per row (call 1, put -1). Output
includes mean CPU seconds per full strip, status, and local normal vol
at each requested strike.

## Verification and tradeoff

On the original grids, 63 option prices agreed with compiled QuantLib
1.44 to 5.11e-12 per $100 of forward, and the maximum diffusion
comparison gap was 3.11e-9 in the same units. An independent SciPy
sparse matrix exponential gave $5.07957366 on the exact same 101-node
grid; rollback error fell from $0.004702 at 20 CN steps to $0.00002842
at 320. This measures time integration, not continuous-model accuracy.

Each panel below uses the same seven strikes on the same $100-forward
synthetic input as the two-factor benchmark. Differences are maxima
versus the refined two-factor reference, in dollars per share.

| Panel | Short-maturity formula | One-dimensional local vol |
|---|---:|---:|
| One week, gamma=1 | 0.00052 | 0.00050 |
| One month, gamma=1 | 0.00058 | 0.00116 |
| One year, gamma=1 | 0.01437 | 0.04024 |
| Three years, gamma=1 | 0.10072 | 0.22599 |
| Three years, gamma=0.75 | 0.06977 | 0.18386 |
| Three years, gamma=1.25 | 0.13271 | 0.27084 |

The refined one-dimensional runs were about 25–114× faster than the
default two-factor runs on this machine. These are different models
and grid tiers, **not** speedups at equal error. On the three-year
gamma=1.25 strip, the refined local-vol price moved by at most
$0.000071 in the higher-node wider-domain check, far smaller than its
gap from the two-factor PDE. The short formula was closer than the
local-vol approximation at one and three years on these panels.
There is no case here for replacing the full PDE by default.

See [raw benchmarks](../benchmarks/zabr_lv.json) and the
[reproduction tool](../tools/check_zabr_lv.py). The optional compiled
reference uses `c++ -O2 -std=c++17 tools/zabr_lv_quantlib.cpp -lQuantLib -o zabr_lv_quantlib`
with a QuantLib 1.44 installation. Neither QuantLib nor SciPy is a
native build dependency. Verification used Linux, not native Windows.
