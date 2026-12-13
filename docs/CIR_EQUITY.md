# Black–Scholes equity with CIR short rates

This is a **targeted QuantLib port with a corrected model operator**. It
adapts [FdCIRVanillaEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdcirvanillaengine.cpp)'s
two-state split finite-difference design to the qf-equity grid and event
interfaces. It is not a price-for-price clone of the v1.41 engine.

Under the pricing measure the model is

```text
dS/S = (r - q) dt + vol dW_S
dr   = kappa (theta - r) dt + eta sqrt(r) dW_r
corr(dW_S, dW_r) = rho
```

The discount is the pathwise money-market discount. The CIR parameters
determine the initial discount curve; there is no deterministic shift
to fit a supplied market curve. The model permits zero but
not negative short rates.

## QuantLib compatibility

In v1.41, [FdmCIROp](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/operators/fdmcirop.cpp)
scales the rates second derivative by `eta**2*r` (the
[stencil](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/operators/secondderivativeop.cpp)
approximates the full second derivative). Its mixed derivative is scaled
by `2*rho*eta*vol`. Those are not the Itô generator coefficients of the
[stated CIR process](https://github.com/lballabio/QuantLib/blob/v1.41/ql/processes/coxingersollrossprocess.hpp).
For `x=log(S)`, this implementation instead uses
`0.5*eta**2*r` and `rho*eta*vol*sqrt(r)` respectively. In particular,
at zero rates, the short-rate diffusion and its covariance with stock
vanish. We did not add a legacy switch for the inconsistent operator.
The port is tested against independent models and solvers, not by
matching that upstream option engine. Notices are in
`licenses/quantlib-cir-vanilla.txt` and `licenses/quantlib-heston-fd.txt`.

## Interface

`cir_equity_price` and `cir_bond_discount` from `qf_cir_equity` are
pure elemental. Pass conformable strike/side arrays if desired; each
contract is solved separately. For example:

```fortran
use qf_equity, only: dp, qf_put
use qf_cir_equity, only: cir_parameters, cir_equity_result, cir_equity_price
type(cir_parameters) :: p
type(cir_equity_result) :: answer(3)
p = cir_parameters(0.03_dp, 1.1_dp, 0.055_dp, 0.16_dp, -0.6_dp)
answer = cir_equity_price(qf_put, 100.0_dp, [90.0_dp,100.0_dp,110.0_dp], &
                          2.0_dp, 0.025_dp, 0.22_dp, p, american=.true.)
```

- Inputs use year fractions and annualized continuous yield `q`. Rates,
  volatilities and correlation parameters are decimal, not percent.
- European is the default. Use `american=.true.` or pass an
  `exercise_schedule` listing early Bermudan times (expiry is implicit).
  American exercise is projected on the time grid and converges as the
  grid is refined.
- An optional `cash_dividends` schedule uses nonnegative fixed amounts
  strictly before expiry. Coincident decisions use pre-drop spot by
  default; pass `before_cash=.false.` for post-drop spot. Continuation
  sees the post-drop spot; negative stock after a drop is floored at zero.
- `spot_steps`, `rate_steps`, `time_steps` and `domain_scale` control
  refinement. The grid is in log spot and nonnegative short rate,
  concentrated near spot and near low rates. At zero rates use the
  inward drift and at the upper rate boundary use a one-sided drift.
  When the rate path is deterministic, a European option without cash
  dividends reduces exactly to Black with the integrated discount.
- Result fields include price, spot delta/gamma from grid derivatives,
  the top rate and the number of time integrations. Check status before
  using them. Greeks at exercise kinks are grid diagnostics, not smooth
  sensitivities. The initial implementation limits expiry to 15 years,
  strike/spot to [0.05, 20], and the total grid budget; no dated curve
  fitting or quanto adjustment.

## Reproduce

```sh
fpm run --profile release cir_equity < fixtures/cir_equity.txt
python tools/check_cir_equity.py PATH_TO_CIR_EQUITY
```

Header: spot, maturity, yield, equity volatility, initial rate, mean
reversion, long-run rate, rate volatility, equity–rate correlation, spot
steps, rate steps, time steps, early date count, cash count, American
flag, pre-drop exercise flag, number of contracts. Follow it with a line
of early times (if any), one time/amount line per dividend, and one
side/strike line per contract.

The optional Python verifier uses NumPy/SciPy and QuantLib 1.41. It
checks the CIR zero-coupon discount against QuantLib, European prices at
zero correlation against integrated-rate affine Fourier inversion,
deterministic-rate cash/exercise timing against Gaussian quadrature, and
constant-rate American prices against QuantLib's Black–Scholes grid. For
signed correlation with stochastic rates, a second independently
assembled sparse Crank–Nicolson PDE checks European and Bermudan prices.

The [verification table](cir_equity_checks.csv) reports coarse and fine
prices against their references. The finer grid is 448 stock,
112 rate and 420 nominal time steps. Across 30 prices the maximum
absolute difference was below $0.0015 per share.

In the synthetic two-year $100-stock example, raising stock–rate
correlation from −0.6 to +0.6 changes the $100 European call from
$12.96 to $14.03. With correlation +0.6 and a $10 drop at the single early
decision date, the Bermudan call is $10.69 when the decision uses the
pre-drop stock and $9.50 when it uses the post-drop stock. These are
specific to the inputs, not general sensitivity or pricing guarantees.

## Term inputs and calendar theta (0.138)

This follow-up ports the time-dependent equity inputs used by
[QuantLib's CIR equity operator](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/operators/fdmcirop.cpp),
and adds the calendar theta exposed by
[FdCIRVanillaEngine](https://github.com/lballabio/QuantLib/blob/v1.41/ql/pricingengines/vanilla/fdcirvanillaengine.cpp).
The native engine keeps its corrected CIR coefficients, its own mesh,
and its event ordering. It does not reproduce the upstream engine's
numerical output with the different generator.

Construct a `cir_equity_market` with
`make_cir_equity_market(end_time, yield, vol, market, status)`.
Each element supplies the **annualized continuous dividend yield** and
**annualized forward volatility** on the interval ending at that time;
the first interval starts at zero. End times must be positive and
strictly increasing. Expiry must not exceed the last end time. A change
at expiry does not affect that option. The solver integrates
`yield * dt` and `vol**2 * dt`, not implied volatility times time.
For a single strike, convert cumulative Black variances to interval
volatilities by taking the square root of successive variance
differences divided by interval lengths. This is not a local volatility
surface or a fitted short-rate curve. Any strike-specific volatility
term input must be supplied separately by the caller.

Use `cir_equity_term_price(side, spot, strike, maturity, p, market, ...)`.
It is pure elemental and accepts the same exercise/dividend controls as
`cir_equity_price`. Grid intervals end at each change and each distinct
cash/exercise event. A coincident term change does not reorder cash and
exercise. In the deterministic-rate European limit without cash, the
implementation uses exact discounting and integrated Black variance.

Both entry points now return `theta`: price change per **calendar year**
of elapsed time, holding spot and the current short rate fixed, with
expiry and future cash, exercise and regime dates held fixed. The
deterministic-rate Black limit uses the analytic derivative away from
payoff kinks. The grid prices use the difference from the nearest
positive-time grid snapshot; check refinement before trusting theta
near an exercise boundary or a very near event. In the continuous
exercise region, theta is zero away from the boundary when exercise
remains optimal. An expired or invalid option has no theta.

```sh
fpm run --profile release cir_equity -- --term --theta < fixtures/cir_equity_term.txt
python tools/check_cir_equity_term.py PATH_TO_CIR_EQUITY
```

With `--term`, after the ordinary header (whose flat yield and
volatility are ignored), give the number of regimes and one
`end_time yield volatility` line per regime. Then give the same early
dates, dividends and contracts as before. `--theta` appends one CSV
column; the default command and CSV format are unchanged.

The [term verification table](cir_equity_term_checks.csv) covers 32
prices, including European affine-rate and deterministic-limit
references and independent Gaussian quadrature for a coincident
dividend and Bermudan exercise at the regime change. Reversing the
two regimes keeps total yield and variance unchanged; the European
ATM call is about $14.06 in both cases at zero equity–rate
correlation, but the ATM Bermudan put without cash goes from about
$12.28 to $13.61 in the native example. The verifier also checks
calendar theta by moving the valuation time while keeping events at
their original dates.
