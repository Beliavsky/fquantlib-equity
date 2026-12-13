# Forward SABR European and Bermudan vanilla pricing

**Targeted QuantLib 1.41 port.** The port follows the stochastic model in
[FdSabrVanillaEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdsabrvanillaengine.cpp)
and the differential operator in
[FdmSabrOp](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/operators/fdmsabrop.cpp).
The Fortran solver uses its own nonuniform grids, boundaries, terminal
cell averaging and Hundsdorfer–Verwer ADI rollback. See
[attribution](../licenses/quantlib-sabr.txt).

The state is the driftless **forward** `F`, with state coefficient
`alpha(t) * F**beta` and lognormal stochastic `alpha(t)`. The two
Brownian shocks have correlation `rho`. Zero is absorbing, including
the `beta=0` endpoint; this endpoint is **not** an unconstrained
normal model with negative forwards. The engine uses discounting
separately from the driftless dynamics. For a Bermudan, early exercise
pays the payoff on the **then-current forward state**. It does not
price early exercise on an equity spot with dividends by treating
the spot as a forward.

## Interface

```fortran
use qf_equity, only: dp, qf_put, qf_ok
use qf_sabr, only: sabr_parameters, sabr_result, sabr_vanilla_price
type(sabr_parameters) :: p
type(sabr_result) :: v
p = sabr_parameters(2.5_dp, .5_dp, .45_dp, -.4_dp)
v = sabr_vanilla_price(qf_put, 100._dp, 100._dp, 1._dp, .04_dp, p)
! Inspect price only if v%status == qf_ok
```

Pure elemental with optional `forward_steps`, `vol_steps`,
`time_steps`, `exercise`, and `domain_sd`. Exercise is an optional
`qf_exercise:exercise_schedule` of dates in years from valuation,
strictly before expiry and optionally including valuation. Omitting it
(or supplying an empty schedule) gives European exercise. A flat
continuously compounded discount rate is supported. At `nu=0`
European prices dispatch directly to the analytic CEV engine, and
Bermudans dispatch to the driftless CEV exercise grid. At `alpha=0`
the forward remains deterministic. `forward_max` reports the upper
forward grid point for a non-degenerate two-factor solve; it is not
the support of the model.

Scope: positive initial forward and strike, `0 <= beta < 1`,
`abs(rho) < 1`, and finite grid budgets. Very wide or extreme parameter
sets can return invalid or no convergence rather than going beyond the
grid safeguards. There is no displaced/SABR smile calibration, no
cash dividend schedule and no continuous American exercise in this
first module. Curve-derived forward breaks and per-expiry parameter
changes are not modeled.

## Try it

```text
fpm run --profile release sabr_vanilla -- fixtures/sabr_panel.txt
```

Input is whitespace-separated. Header:
`CASES FORWARD_STEPS VOL_STEPS TIME_STEPS DOMAIN_SD`.
Each case starts with
`SIDE FORWARD STRIKE YEARS RATE ALPHA BETA NU RHO DECISIONS`, with
side 1 (call) or −1 (put), followed by one year fraction per early
decision. Output is CSV with a status per row.

The reference script `tools/check_sabr.py SABR_VANILLA_EXE` checks
European and scheduled-exercise prices against QuantLib 1.41, and
compares the absorbing `beta=rho=0` case to a separate conditional
Brownian calculation. The latter integrates the stochastic clock with
scrambled Sobol samples and prices the conditional absorbing transition
by reflection. The native test also checks the CEV limit, put–call
parity, driftless exercise and forward rescaling. QuantLib and SciPy
are needed only for verification.

In the bundled reference run, 30 European prices matched to
$0.00110 per $100 of forward and 10 Bermudan prices matched to
$0.01733 per $100 of forward, with five parameter sets. The larger
Bermudan tolerance is intentional; this is an independent spatial
discretization and boundary treatment, not a bitwise match.
In the separate absorbed-normal case with initial forward 1, the
solver returned 0.19301867 versus 0.19302408 for the conditional clock
mixture (estimated sampling standard error 0.0000043).
