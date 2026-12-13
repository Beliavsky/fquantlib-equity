# Multi-point concentrating mesh for option strips

**Targeted QuantLib port:** the multi-center density of
[QuantLib 1.44 Concentrating1dMesher](https://github.com/lballabio/QuantLib/blob/v1.44/ql/methods/finitedifferences/meshers/concentrating1dmesher.cpp).
**qf-equity integration:** the strip still places spot exactly at the middle
node and shares one grid across calls and puts, keeping its existing domain,
cash-event remap, Greeks, and exercise solver. See the [license and
attribution](../licenses/quantlib-concentrating-mesh.txt).

The density in log-spot coordinates is proportional to the square root
of the sum over centers of 1 / ((x - center)^2 + b^2), where b is 5% of the
full log-domain width. Instead of shooting the upstream ODE, the native
implementation integrates its inverse density with composite Gauss-Legendre
quadrature and inverts the cumulative mass with safeguarded Newton steps.
It splits the mass allocation at spot, keeping half of the intervals on each
side. This differs from QuantLib's interpolation for mandatory nodes.
Other centers attract nearby nodes but do not force a node at each strike,
which avoids arbitrarily small intervals when strikes are close. Equal or
numerically indistinguishable centers are coalesced after sorting.

## Use

Add `mesh_strikes=[90._dp,100._dp,110._dp]` to a
`qf_fd_strip::finite_difference_strip` call. The strikes are in price
units, there can be up to 16 entries, and spot is included automatically.
Omitting the argument or passing an empty array reproduces the existing
grid exactly. Invalid strike values are rejected; anchors outside the
computed log-price domain return the bad-grid status for stochastic rows.
There is no automatic anchor selection. This applies to the flat-rate,
shared Black–Scholes strip (both time schemes, American/European, shared or
row volatility and optional cash dividends), not the separate scalar,
dated-curve, Bermudan, or stochastic-volatility engines.

On Windows (or a Unix shell), from the extracted project:

```text
fpm run --profile release american_fd_cash_strip -- 100 0.0821917808219178 0.05 0.015 0.25 128 192 fixtures/fd_multi_mesh_cash.csv fixtures/fd_multi_mesh_strikes.csv --scheme=trbdf2 --mesh-strikes=90,100,110
```

The benchmark program also accepts the input in
[`fixtures/fd_multi_mesh_demo.txt`](../fixtures/fd_multi_mesh_demo.txt):
`count NX NT reps scheme american cash_count anchor_count spot years rate yield volatility`,
then cash rows `time amount`, one line of anchors if nonempty, then option
rows `side strike`. See [reproduction script](../tools/check_fd_multi_mesh.py)
for the strip configurations and [reference C++ driver](../tools/concentrating_mesh_quantlib.cpp)
for the optional QuantLib check. SciPy and QuantLib are not build dependencies.

## Findings

With exact spot pinning disabled for the upstream comparison, 772 native
nodes matched QuantLib 1.44 to 9.6e-13 log-price units. An independent SciPy
integration checked 1,544 nodes with and without pinning; the largest
normalized cumulative-mass error was 3.8e-15. Native stability and API
tests check endpoints, spot, strict spacing, ordering and duplicates,
invalid inputs, and the unchanged default. The production CSV driver was
also checked against v0.182 with the default and against reordered anchors.

The same-node study used 42 options per panel, 192 requested TR-BDF2 time
steps on both meshes, and maxima across both puts and calls. European
references are analytic Black–Scholes. American references are native
1,536-interval, 1,024-step solves on both meshes; their gamma disagreement
was 2.66e-7. Selected results at **128 intervals**:

| Panel | Max price error, default → multi | Max gamma error, default → multi |
|---|---:|---:|
| European, 7-day wide strip, strikes 80–120 | $0.00133 → $0.00169 | 0.0000499 → 0.0000901 |
| European, 30-day downside strip, strikes 65–105 | $0.00252 → $0.00205 | 0.0000533 → 0.0000426 |
| American, 30-day wide strip, one $4 dividend | $0.00107 → $0.00110 | 0.0000491 → 0.0000590 |

On the downside strip the anchors improved worst gamma error at all five
tested node counts, by about 17–28%. On the short wide European strip they
worsened gamma at every tested node count. The American cash strip was
mixed across resolutions. Spreading nodes among the strikes can take them
away from the spot stencil where gamma is measured. **Keep the existing
grid as the default**; select anchors only after verifying against a fine
grid on a representative strip. There is no general speed or accuracy
claim. See [all results](../benchmarks/fd_multi_mesh.json). Verification
was on Linux, not native Windows.
