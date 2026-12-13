# Bermudan Variance Gamma

**qf-equity extension, not a QuantLib port.** Price vanilla calls and
puts on a common exercise schedule under the existing Variance Gamma
model. The deterministic pricer needs no random seed or time steps
between exercise dates. Inputs are spot, strikes, time in years, flat
continuously compounded rates and dividend yields in the flat API, and the existing
`vg_parameters(sigma,nu,theta)`. The [cash-dividend extension](VG_BERMUDAN_CASH.md) allows fixed drops.
Continuous American exercise is not supported.
The [dated API](VG_BERMUDAN_DATED.md) also supports nonflat deterministic carry.

Run the demo from the project root:

```text
fpm run --profile release vg_bermudan_demo
```

Use `vg_bermudan_price` for one option or `vg_bermudan_strip` for
a mixed array of calls and puts, in module `qf_vg_bermudan`. Both are
pure. The strip shares one normalized spot/strike grid per side.
Expiry is always an exercise date; supply additional dates through
`make_exercise_schedule`. Omit the schedule or pass an empty schedule
for European pricing. Include time zero only if immediate exercise
is permitted. The result has `price`, `european`, `premium`
(Bermudan minus European), `status`, and `grid_points` (zero on
analytic shortcuts).

```fortran
call make_exercise_schedule([0.25_dp,0.50_dp,0.75_dp],schedule,status)
if (status/=qf_ok) error stop "Invalid exercise schedule"
put=vg_bermudan_price(qf_put,100._dp,100._dp,1._dp,0.06_dp,0.035_dp, &
                      vg_parameters(0.22_dp,0.21_dp,-0.28_dp),schedule,half_points=768)
if (put%status/=qf_ok) error stop "Variance Gamma pricing failed"
```

Default `half_points=256` gives 513 grid points over
`log(spot/strike)=[-log_span,log_span]` with default `log_span=3`.
A nontrivial price requires the initial spot/strike inside the grid.
Grid limits are 32–1,023 half-points and 0.25–5.5 log-span. The engine
returns `qf_no_convergence` if a required European kernel is outside
its numerical range or the requested rollback exceeds its work limit.
For sensitive calculations check both finer spacing and a wider domain
at comparable spacing. The output does not claim a certified error
bound.

## Method and verification

At each decision, decompose the value into its analytic European price
and an early-exercise premium. Compare the intrinsic-minus-European
value with the discounted continuation of the premium. Approximate
the premium by straight segments in spot on the log-spaced grid,
with affine tails based on in-the-money asymptotic slopes. Each slope
change is a call/put weight. Price the resulting portfolio exactly
under the existing European VG transition kernel; put-call parity
collects the deep intrinsic terms into a single interpolated value.
This avoids any time discretization of the VG process itself or
regression of the exercise rule. For the one-sided Gamma limit
(`sigma=0`), the European kernels use incomplete gamma probabilities
under the base and stock-tilted laws.

Independent checks use direct Bessel-density quadrature at one
exercise date and log-density convolution on a finer grid for
quarterly exercise. For the 12 one-date and six quarterly benchmarks,
the 1,537-node grid matched within $0.00016 per share (the 257-node
grid within $0.00548). The tests include either sign of jump skew,
one-sided Gamma returns, the Black–Scholes limit, immediate and
expiry-only exercise, and nested schedules. The independent Python
fixture generator requires NumPy/SciPy; running the Fortran tests
does not.

With the demo model, a one-year ATM put is $8.06491 European,
about $8.28462 with one midyear date, and $8.39319 with quarterly
exercise (independent reference values).

Model reference: [Madan, Carr and Chang (1998), The Variance Gamma Process and Option Pricing](https://doi.org/10.1023/A:1009703431535).
