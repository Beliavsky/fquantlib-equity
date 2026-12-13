# Fixed-beta SABR smile calibration

**Targeted QuantLib 1.41 port.** Uses the Hagan lognormal implied-volatility
approximation and fixed-beta calibration convention of
[QuantLib's SABR formula](https://github.com/lballabio/QuantLib/blob/v1.41/ql/termstructures/volatility/sabr.cpp)
and [SABR interpolation](https://github.com/lballabio/QuantLib/blob/v1.41/ql/math/interpolations/sabrinterpolation.hpp).
The Fortran optimizer uses bounded multistart least squares, not a
translation of QuantLib's optimizer. See the [license](../licenses/quantlib-sabr-smile.txt).

This module fits **one expiry** of positive-forward, positive-strike
Black implied volatilities. The caller fixes beta and fits alpha, nu,
and rho. The default fits equally weighted volatility errors; optional
vega weighting uses the normalized Black vegas of the input quotes.
The fit is unshifted lognormal only: no displaced or normal SABR,
no fitting beta, and no assumption of a joint term structure.

## API and CLI

- `sabr_lognormal_vol(forward,strike,t,model)` is pure elemental and
  returns decimal Black volatility, or NaN on invalid inputs or
  nonpositive formula results. The formula admits beta=1, although
  the existing SABR FD price check requires beta<1.
- `fit_sabr_smile(forward,t,beta,strikes,market_vols,vega_weighted)`
  is pure. Strikes must be increasing, with 3 to 256 inputs.
  The fitted `sabr_parameters` can be passed to the [FD solver](SABR.md)
  under its separate domain restrictions. The result contains plain
  and weighted RMS, maximum absolute error, Jacobian rank and a
  parameter-bound flag. Check the status; an ill-conditioned fit
  can return usable smile levels without identifying all three
  free parameters.
- The fitter bounds normalized initial volatility alpha/F^(1−beta)
  in [0.00001,5], nu in [0,5], and rho in [−0.995,0.995].

```text
fpm run --profile release sabr_calibrate -- fixtures/sabr_calibration_panel.txt
```

Header: `N_TRAIN N_QUERY FORWARD YEARS RATE BETA VEGA_WEIGHT FD_CHECK`.
Flags are both 0 or 1; the rate is continuously compounded. Supply
`STRIKE VOL` for each training row, then `SIDE STRIKE` for each query
(side 1 call, −1 put). Query rows have **no input prices** and cannot
affect the fit. With `FD_CHECK=1`, outputs include both the Black price
from the Hagan volatility and the price from the SABR diffusion at
the same fitted parameters. Reading only the Hagan vol does not
require running the FD solver. The diagnostic line starts with `#`.

## Validation and limits

For a synthetic 0.75-year smile generated with beta=0.5, fixing beta
at 0.25 or 0.75 still fit to just **0.413 or 0.432 volatility basis
points RMS**. A small smile error does not identify beta.
The reference script checked 36 out-of-sample implied vols against
QuantLib 1.41 in six fits (equal and vega weighting) and independently
checked the fitted parameters with SciPy. Maximum implied-vol
difference was 4.84e-11 in decimal units.

For the fitted beta=0.5 smile, using exactly the same parameters in
the two pricers gave differences of up to **$0.050** per $100 forward
across six held-out strikes. An IV fit error and an approximation
price error measure different things.

Run the reproducible checks with:

```text
python tools/check_sabr_smile.py SABR_CALIBRATE_EXE --fd SABR_VANILLA_EXE
```

Neither QuantLib nor SciPy is required to use or build the Fortran code.

A second experiment generated all prices with a refined SABR FD solver
and fitted Hagan only to the seven training strikes. The training
error was 0.032 vol bp. On six unseen strikes the fitted approximation
missed the original diffusion prices by at most $0.00114 per $100
forward. Passing those same fitted parameters back into the diffusion
solver increased the maximum error to $0.04470. The fast formula can
fit a diffusion-generated smile well without recovering the parameters
one would get by calibrating the diffusion itself.

In the two-year downside stress (F=100, alpha=2.4, beta=0.5, nu=1.2,
rho=−0.6), calls at strikes 10, 15 and 20 gave a **−$0.07165 butterfly**
under Hagan, versus **+$0.01609** in the FD solver and **+$0.01611**
on a wider, refined FD grid. This is a wide-wing stress, not a typical
at-the-money error. The module does not silently repair negative
butterflies or claim the approximation is arbitrage-free.
