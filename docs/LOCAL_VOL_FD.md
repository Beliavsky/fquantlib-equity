# Local-volatility finite differences

This is a **targeted QuantLib port** of the local-variance coefficient evaluation
in [QuantLib 1.41's FdmBlackScholesOp](https://github.com/lballabio/QuantLib/blob/v1.41/ql/methods/finitedifferences/operators/fdmblackscholesop.cpp).
It uses qf-equity's existing log-stock grid, drift-matching stencil, boundary
handling and American complementarity solver, not the QuantLib C++ mesh or
exercise discretization. See `licenses/quantlib-local-vol-fd.txt`.

Use the `pure` function `qf_fd:local_vol_fd_price` with a supplied pure,
non-elemental Fortran callback. The callback returns annualized volatility
(not variance or implied volatility) for an absolute stock price and time in
years since valuation. The solver evaluates it at every interior stock node and
the midpoint of each rollback step in forward calendar time. It uses the same
diffusion in the log-price drift and second derivative.

```fortran
out = local_vol_fd_price(qf_put, 100._dp, 105._dp, 0.75_dp, 0.04_dp, 0.02_dp, &
    sigma, 0.30_dp, 600, 900, american=.true., concentrated=.true.)
! sigma must be a PURE function with this interface:
pure real(dp) function sigma(time, spot) result(vol)
    real(dp), intent(in) :: time, spot
    vol = 0.23_dp + 0.035_dp*time - 0.065_dp*tanh(1.7_dp*log(spot/100._dp))
end function sigma
```

The positional value after the callback is `mesh_vol`, a positive volatility
scale **only for sizing the domain**. It is not substituted into the PDE. Choose
a scale representative of (or conservatively above) the local volatility over
the relevant spot and time range. Check increasing grid resolution and domain
width independently; the function must be valid across the grid, not just near
today's spot. The accepted sampled values are finite and in `[0, 1.e12]`.
Bad samples give `fd_invalid_local_vol`; the pricer never silently substitutes
another volatility. At expiry it returns intrinsic without sampling.

Use `american=.false.` for European exercise, `american=.true.` for American
exercise, or a supplied `exercise` schedule without an `american` flag for
Bermudan exercise. Fixed cash dividends and piecewise rate/yield paths share
the existing finite-difference event handling. The optional variance clock of
the constant-volatility API is not exposed here; time dependence belongs in
the supplied local-volatility function. Delta and gamma come from the solved
grid for the supplied function held fixed, not from a bumped or refitted smile.

The port does **not** infer local volatility from quotes, interpolate a fitted
implied-volatility surface, or choose a smile convention for scenario P&L.
The constant-volatility `finite_difference_price` interface remains elemental
and unchanged.

Run the example and checks from the package root:

```sh
fpm run --profile release local_vol_demo
fpm test --profile release test_local_vol
```

The test covers the constant and time-only limits, callback rejection, and 12
European/American call/put comparisons against QuantLib 1.41 at strikes 85,
100, and 115. The QuantLib input surface is a dense tabulation of the smooth
function above. An independent SciPy log-grid solver uses a different stencil
and a fine Bermudan approximation for American exercise. To repeat that
comparison, run `python tools/compare_local_vol.py PATH_TO_LOCAL_VOL_DEMO`
and append `--quantlib` if the QuantLib Python package is installed.
