# European, Bermudan and American CEV strike strips

This is a **qf-equity extension**, using a native one-factor finite
difference grid; it is tested against QuantLib rather than translated
from its FD engine. The [analytic European CEV engine](CEV.md) remains
the targeted QuantLib port.

```text
fpm run --profile release cev_exercise_demo
fpm test --profile release test_cev_fd
```

Use `qf_cev_fd`:

- `cev_fd_strip(side,f0,strike,t,alpha,beta,r,space_steps,time_steps, &
  american,exercise_times)` takes the same driftless state as QuantLib,
  with flat continuous discount rate `r`.
- `cev_spot_fd_strip(side,spot,strike,t,alpha,beta,r,q,space_steps,time_steps, &
  american,exercise_times)` uses equity spot drift `r-q` with flat rates
  and continuous yield. Do not expect the driftless and spot exercises to agree.

Supply arrays of strikes and rights (`qf_call` or `qf_put`) of equal
length and a common expiry. Results contain `price` and `status` in input
order. Grid nodes, time intervals and the tridiagonal factorization on
each step are shared, though option values and exercise decisions are
separate. The pricing functions are pure.

The default is European. Set `american=.true.` for exercise from valuation
through expiry, or pass a strictly increasing `exercise_times` array in
years for Bermudan exercise. Expiry is always available; valuation-date
exercise in a Bermudan requires a zero in the array. Do not combine a
nonempty exercise array with American mode. All exercise dates are exact
time-grid knots; the number of steps can exceed the requested target.

The grid is in normalized price, includes zero, and places a node at the
initial state. It uses projected Crank–Nicolson with implicit half-steps
at maturity and after scheduled exercise, and an upwind drift stencil
where the centered stencil loses monotonicity. The far boundary uses
deterministic exercise values; refine the mesh for results sensitive to
the boundary or strike resolution. For an absorbing zero and positive
rates a put pays at the next exercise opportunity, not necessarily at
expiry. The rollback applies the post-decision boundary value after
projecting at a scheduled exercise, not during the preceding propagation.

The first grid covers `0 <= beta <= 1`, maturity up to 20 years, up to
512 contracts, 40–6,000 price intervals and 4–20,000 target time steps.
It bounds the drift and normalized volatility range to keep the mesh
usable; unsupported inputs return a non-OK status. Beta above one,
Greeks and term structures are not included. See [cash dividends](CEV_CASH.md) for the optional spot schedule.

## Validation

The 216 standard driftless checks cover both rights and three exercise
styles. An independent one-decision quadrature uses the known
Poisson/gamma transition for beta=0.5, explicitly retaining the atom at
zero. On the absorbing ATM example (initial state/strike 0.07, alpha 0.4,
rate 15%, T=2, exercise at year 1), the exact driftless prices are
0.0363493176 European and 0.0401903301 Bermudan for the put.
QuantLib 1.41 returned 0.0366872954 on the Bermudan put at 2,400×2,400,
while its European put and Bermudan call agreed with the oracle to
about 6.1e-8. Refining the QuantLib mesh did not close the Bermudan put
gap. The independent oracle, not QuantLib agreement, is the test for
this boundary case. In the same example the driftless call gains early
exercise value, but the equity-spot call with zero dividend yield does not.

Regenerate the optional reference data with QuantLib 1.41 and SciPy using
`python tools/generate_cev_fd_fixtures.py`.
