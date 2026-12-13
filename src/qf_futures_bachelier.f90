! Dated European futures options under the normal (Bachelier) model.
module qf_futures_bachelier
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_invalid
    use qf_bachelier, only: normal_result, normal_price
    use qf_futures_market, only: futures_option_market, futures_premium_style, futures_daily_margin, futures_option_terms
    implicit none
    private
    real(dp), parameter :: phi0 = 1/sqrt(2*acos(-1.0_dp))
    public :: futures_option_market, futures_premium_style, futures_daily_margin, normal_result
    public :: bachelier_futures_option, bachelier_futures_strip
contains
    pure elemental function bachelier_futures_option(market, side, strike, volatility) result(out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side
        real(dp), intent(in) :: strike, volatility
        type(normal_result) :: out
        real(dp) :: nan, f, df, t, root_t
        integer :: status

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = normal_result(nan, nan, nan, nan, qf_invalid)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([market%futures_price, strike, volatility]))) return
        f = market%futures_price
        if (max(abs(f),abs(strike)) > 1.0e60_dp .or. volatility < 0 .or. volatility > 1.0e160_dp) return
        call futures_option_terms(market, t, df, status)
        if (status == qf_invalid) return
        if (t < 0) then
            out%status = status
            return
        end if
        out = normal_price(side, f, strike, t, df, volatility)
        if (out%status == qf_invalid) return
        root_t = sqrt(t)
        ! At zero standard deviation, use intrinsic and its Greeks away
        ! from the strike. At the kink only right vega is well-defined.
        if (volatility*root_t <= 0.0_dp) then
            if (f == strike) then
                out%vega = df*phi0*root_t
            else
                out%delta = 0.0_dp
                if (side*(f-strike) > 0) out%delta = side*df
                out%gamma = 0.0_dp
                out%vega = 0.0_dp
            end if
        end if
    end function bachelier_futures_option

    pure subroutine bachelier_futures_strip(market, side, strike, volatility, out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: strike(:), volatility(:)
        type(normal_result), intent(out) :: out(:)
        real(dp) :: nan

        if (size(side) /= size(strike) .or. size(volatility) /= size(strike) .or. size(out) /= size(strike)) then
            nan = ieee_value(0.0_dp, ieee_quiet_nan)
            out = normal_result(nan, nan, nan, nan, qf_invalid)
            return
        end if
        out = bachelier_futures_option(market, side, strike, volatility)
    end subroutine bachelier_futures_strip
end module qf_futures_bachelier
