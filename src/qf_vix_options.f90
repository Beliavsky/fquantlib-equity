! VIX options priced on their own expiry's VIX future: Black-76 quoting and
! implied volatility, Heston dynamics on the future (rho > 0 gives the upward
! VIX smile), and per-expiry SABR. A VIX option and the VIX future of the same
! expiry settle on the same value, so the future is the martingale underlying.
! These models fit VIX smiles; they do not link them to SPX options.
module qf_vix_options
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, iv_result, black_price, bsm_implied_vol
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use qf_heston_calibration, only: heston_price_slice, heston_fit_result, heston_staged_fit, &
        fit_heston_prices_staged, heston_cal_cos
    use qf_sabr, only: sabr_parameters
    use qf_sabr_smile, only: sabr_fit_result, sabr_lognormal_vol, fit_sabr_smile
    implicit none
    private
    public :: vix_option_black76, vix_option_implied_vol
    public :: vix_option_heston, fit_vix_option_heston
    public :: vix_option_sabr_vol, vix_option_sabr, fit_vix_option_sabr
contains
    ! Present value of a European VIX option; futures, strike and price in index points.
    pure elemental function vix_option_black76(side, futures, strike, maturity, rate, volatility) result(price)
        integer, intent(in) :: side
        real(dp), intent(in) :: futures, strike, maturity, rate, volatility
        real(dp) :: price

        price = ieee_value(0.0_dp, ieee_quiet_nan)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([futures, strike, maturity, rate, volatility]))) return
        if (futures <= 0.0_dp .or. strike <= 0.0_dp .or. maturity < 0.0_dp .or. volatility < 0.0_dp) return
        if (abs(rate*maturity) > 40.0_dp) return
        price = black_price(side, futures, strike, exp(-rate*maturity), volatility*sqrt(maturity))
    end function vix_option_black76

    ! Black-76 implied volatility on the futures price (Black-Scholes with q = r).
    pure elemental function vix_option_implied_vol(side, futures, strike, maturity, rate, price) result(iv)
        integer, intent(in) :: side
        real(dp), intent(in) :: futures, strike, maturity, rate, price
        type(iv_result) :: iv

        iv = bsm_implied_vol(side, futures, strike, maturity, rate, rate, price)
    end function vix_option_implied_vol

    ! Heston dynamics on the VIX future: dF/F = sqrt(v) dW, with v a CIR process
    ! and corr(dW, dW_v) = model%rho. The future has zero drift, so spot = F, q = r.
    pure elemental function vix_option_heston(side, futures, strike, maturity, rate, model) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: futures, strike, maturity, rate
        type(heston_parameters), intent(in) :: model
        type(heston_result) :: out

        out = heston_price(side, futures, strike, maturity, rate, rate, model)
    end function vix_option_heston

    ! Fit Heston-on-the-future to one expiry's option premiums (present values).
    ! One expiry identifies kappa and theta only weakly; expect them at bounds.
    pure function fit_vix_option_heston(futures, maturity, rate, side, strike, price, start, lower, upper, &
            max_iterations) result(out)
        real(dp), intent(in) :: futures, maturity, rate, strike(:), price(:)
        integer, intent(in) :: side(:)
        type(heston_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(heston_fit_result) :: out
        type(heston_price_slice) :: slice(1)
        type(heston_staged_fit) :: staged

        slice(1)%spot = futures
        slice(1)%maturity = maturity
        slice(1)%rate = rate
        slice(1)%dividend_yield = rate
        slice(1)%side = side
        slice(1)%strike = strike
        slice(1)%price = price
        ! COS warm start, then exact Fourier: about 70x faster than a cold Fourier
        ! fit at the large vol-of-vol and short expiries typical of VIX options.
        staged = fit_heston_prices_staged(slice, start, lower, upper, heston_cal_cos, max_iterations)
        out = staged%fit
    end function fit_vix_option_heston

    ! Hagan lognormal SABR volatility on the VIX future.
    pure elemental function vix_option_sabr_vol(futures, strike, maturity, model) result(vol)
        real(dp), intent(in) :: futures, strike, maturity
        type(sabr_parameters), intent(in) :: model
        real(dp) :: vol

        vol = sabr_lognormal_vol(futures, strike, maturity, model)
    end function vix_option_sabr_vol

    pure elemental function vix_option_sabr(side, futures, strike, maturity, rate, model) result(price)
        integer, intent(in) :: side
        real(dp), intent(in) :: futures, strike, maturity, rate
        type(sabr_parameters), intent(in) :: model
        real(dp) :: price

        price = vix_option_black76(side, futures, strike, maturity, rate, &
            sabr_lognormal_vol(futures, strike, maturity, model))
    end function vix_option_sabr

    ! Fit SABR to one expiry's Black-76 implied volatilities; beta defaults to 1.
    pure function fit_vix_option_sabr(futures, maturity, strike, market_vol, beta, vega_weighted) result(out)
        real(dp), intent(in) :: futures, maturity, strike(:), market_vol(:)
        real(dp), intent(in), optional :: beta
        logical, intent(in), optional :: vega_weighted
        type(sabr_fit_result) :: out
        real(dp) :: b

        b = 1.0_dp
        if (present(beta)) b = beta
        out = fit_sabr_smile(futures, maturity, b, strike, market_vol, vega_weighted)
    end function fit_vix_option_sabr
end module qf_vix_options
