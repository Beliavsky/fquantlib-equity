# Spot Greeks on the Heston and Bates grids

This is a qf-equity extension to the existing Heston and normal-jump Bates
finite-difference pricers, not a translation of QuantLib's Greek interpolation.
They return price, delta and gamma from **one** backward grid solve. The
Greeks are spot derivatives holding initial variance, model parameters,
rates, dividends, diffusion clock, and exercise schedule fixed. They are
not derivatives that adjust variance or recalibrate the model when spot
changes.

```fortran
use qf_equity, only: dp, qf_put, qf_ok
use qf_heston, only: heston_parameters
use qf_heston_fd, only: heston_fd_result, heston_fd_price, sv_greeks_ok

type(heston_parameters) :: model
type(heston_fd_result) :: result

model = heston_parameters(.04_dp, 1.6_dp, .045_dp, .48_dp, -.65_dp)
result = heston_fd_price(qf_put, 100._dp, 100._dp, 1._dp, .04_dp, .01_dp, model, american=.true.)
if (result%status == qf_ok .and. result%greeks_status == sv_greeks_ok) then
    print *, result%price, result%delta, result%gamma
end if
```

The three Greek status codes are exported by both `qf_heston_fd` and
`qf_bates_fd`. They are separate from the pricing status:

| Greek status | Meaning |
| --- | --- |
| `sv_greeks_ok` (0) | Numerical estimate on a stencil that does not mix the exercise obstacle and continuation, or exact payoff derivatives in the exercise plateau or away from the strike at expiry. This is not an error bound. |
| `sv_greeks_exercise_boundary` (1) | Some, but not all, of the sampled nodes are on the positive exercise payoff. Treat the derivatives, especially gamma, as indicative and compare finer meshes. They can be NaN when the price had to be clamped. |
| `sv_greeks_unavailable` (2) | No Greek estimate; delta and gamma are NaN. Examples include failed pricing, the payoff kink at expiry, the deterministic shortcut (no grid), and a material price clamp that did not flag the exercise boundary. |

At a fixed variance node the Greek stencil is the three log-spot nodes
centered at the node nearest the requested spot. Derivatives of its local
quadratic are interpolated across variance (linear in the first variance
cell, quadratic elsewhere). For strike-normalized value `u = V/K` and
`x = log(S/K)`, delta is `K*u_x/S` and gamma is
`K*(u_xx-u_x)/S**2`. The price keeps its original interpolation and
bounds. The estimates are not derivatives of that particular numerical price
interpolant. On a stencil lying wholly on the positive exercise payoff, the
returned delta is exactly +1 for a call or -1 for a put, and gamma is zero.
The boundary flag is local to the grid at valuation, not a certificate that
a Greek is resolved. Short expiries, cash-dividend kinks and a nearby but
unsampled exercise boundary can still require refinement.

The CLI keeps its original five-column output unless `--greeks` is set.
Then it appends `delta,gamma,greeks_status`. The option combines with
`--bates` and `--cash`:

```sh
fpm run --profile release --target heston_fd_vanilla -- --greeks < fixtures/heston_fd_inputs.txt
fpm run --profile release --target heston_fd_vanilla -- --greeks --bates --cash < fixtures/bates_fd_cash_inputs.txt
fpm test --profile release --target test_sv_greeks
python tools/compare_quantlib_sv_greeks.py path/to/heston_fd_vanilla --jobs 4
```

The Python comparison is optional and uses QuantLib 1.41. The European
references differentiate analytic prices by fourth-order spot bumps checked
at two bump sizes. The American references use QuantLib's FD Greeks and
report a second QuantLib grid to show the sensitivity of that reference
itself. The native tests also compare to Black–Scholes in the
constant-variance limit, compare an American put with the 1D FD solver,
and verify exact exercise derivatives, zero-jump equivalence, and parity.

## Verification on the fine comparison grid

Across 42 synthetic contracts on 352 log-spot steps, 100 variance steps
and 400 time steps (32 jump nodes for Bates):

| Cases | Count | Largest absolute delta difference | Largest absolute gamma difference |
| --- | ---: | ---: | ---: |
| European Heston | 12 | 0.000082 | 0.000153 |
| American Heston | 12 | 0.000103 | 0.000281 |
| European Bates | 6 | 0.000496 | 0.000948 |
| American Bates, no cash dividends | 6 | 0.003572 | 0.001739 |
| American Bates, with cash dividends | 6 | 0.000417 | 0.000177 |

The short-dated American Bates example shows that finer spacing alone
does not guarantee a smaller Greek error. For Bates, check jump
quadrature separately as well as the spatial and time resolution. Also
compare convergence away from an exercise boundary rather than
averaging boundary and continuation cases together.

As a boundary check, a half-year constant-variance American put has
strike 100, volatility 20%, rate 7%, and yield 1%. At spot 82 the grid
returns exactly delta -1 and gamma 0. At spot 85 the stencil is flagged
on both the 128- and 256-spot grids (reported gammas about 0.0175 and
0.0172), so the nonzero gamma should not be read as a resolved local
sensitivity. At spot 92 the stencil is in continuation and gamma is
about 0.0393 and 0.0396, respectively.
