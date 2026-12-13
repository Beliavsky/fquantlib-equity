# Initial-volatility vega for the Heston and Bates grids

This is a qf-equity extension, not a QuantLib translation. Every
`heston_fd_result` from the Heston or Bates grid, including the strip calls,
has `initial_vega` and `initial_vega_status`. The analytic pricing interfaces
are unchanged.

The unit is **option-price change per one volatility point**. For example,
if current volatility is 20% and `initial_vega` is 0.21, the first-order
price change for a move from 20% to 21% is about +0.21 in the price's units.
The derivative uses `sigma0=sqrt(v0)` and holds long-run variance, mean
reversion, volatility of variance, correlation, jump parameters, spot, carry,
dividends, clocks and exercise dates fixed. It does not bump `model%sigma`
(vol-of-vol), a Black–Scholes implied volatility, or any volatility
parameters estimated in a new calibration.

The solver evaluates its usual log-spot price interpolant on the applicable
variance rows. It differentiates the local quadratic in initial variance
(linear in the first variance cell), multiplies by `2*sqrt(v0)`, and
converts to one percentage point with `0.01`. It holds the solved grid
fixed in that derivative. No additional rollback is done. A bump and
reprice rebuilds the mesh and can change the discretization error;
when checking a derivative, compare more than one spatial and time mesh.

Status codes reuse the stochastic-volatility Greek constants exported by
both grid modules. The status belongs to **vega alone**, independent of
`greeks_status` for delta/gamma.

| Value | Meaning |
| --- | --- |
| `sv_greeks_ok` | Numerical vega, not an error bound. Exact zero at expiry or when the whole sampled exercise stencil is on the positive payoff. |
| `sv_greeks_exercise_boundary` | The spot/variance price stencil touches both exercise and continuation. Vega is NaN rather than differentiating across it. |
| `sv_greeks_unavailable` | No vega: invalid or failed price, material price clamp, exactly zero starting variance outside an exercise plateau, or deterministic zero-variance shortcut. |

The zero-variance convention is conservative: if the option is at a payoff
kink, a zero chain-rule factor alone does not justify a zero right derivative
with respect to initial volatility. An OK status does not guarantee numerical
resolution near short-dated exercise and cash-dividend kinks.

## Usage and validation

Read `result%initial_vega` after checking `result%initial_vega_status` in
Fortran. In the CLI, `--initial-vega` appends the two new columns. It
combines with `--greeks`, `--cash`, `--bates`, and the dated curve flags.
Existing CSV output is unchanged if the new switch is absent.

```sh
fpm run --profile release --target heston_fd_vanilla -- --greeks --initial-vega < fixtures/heston_fd_inputs.txt
fpm test --profile release --target test_sv_initial_vega
python tools/compare_quantlib_sv_initial_vega.py path/to/heston_fd_vanilla --jobs 4
```

The native tests include the known Black–Scholes derivative in the
deterministic mean-reverting variance limit, bumps of analytic European
Heston and Bates prices, finer reprice bumps on cash-dividend contracts,
and exact/missing status checks. The optional independent QuantLib check
uses analytic European prices and finite differences with American
exercise and cash dividends. Each bump changes only `v0`.

In the 12-contract independent check, the largest absolute gaps in price
units per volatility point were:

| Model and contract | Max gap vs QuantLib bumps | QuantLib mesh/bump sensitivity |
| --- | ---: | ---: |
| Heston, European | 0.0000474 | 0.00000071 |
| Bates, European | 0.0000524 | 0.00000049 |
| Heston, American with cash | 0.000216 | 0.000326 |
| Bates, American with cash | 0.001465 | 0.000367 |

For the European references the last column compares two bump sizes.
For the American references it compares two QuantLib meshes at a fixed
bump. The native cash-strip tests separately compared to finer qf-equity
price bumps, and the largest discrepancy there was 0.000034. These are
sampled tests, not estimates of a universal error bound.
