! European Black-76 futures option conventions; uses the existing native Black kernel.
module qf_futures_black76
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, black_price, qf_call, qf_put, qf_ok, qf_invalid, qf_expired
    use qf_futures_market, only: futures_option_market, futures_premium_style, futures_daily_margin, futures_option_terms
    implicit none
    private
    public :: futures_option_market, futures_premium_style, futures_daily_margin
    real(dp), parameter :: root2 = sqrt(2.0_dp), phi0 = 1/sqrt(2*acos(-1.0_dp))
    type, public :: black76_result
        real(dp) :: price, delta, gamma, vega
        integer :: status
    end type black76_result
    public :: black76_futures_option, black76_futures_strip
contains
    pure elemental function black76_futures_option(market, side, strike, volatility) result(out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side
        real(dp), intent(in) :: strike, volatility
        type(black76_result) :: out
        real(dp) :: nan, f, df, t, root_t, w, m, u, d1, phi
        integer :: status

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = black76_result(nan, nan, nan, nan, qf_invalid)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([strike, volatility, market%futures_price]))) return
        f = market%futures_price
        if (min(f,strike) < 1.0e-75_dp .or. max(f,strike) > 1.0e75_dp) return
        if (volatility < 0 .or. volatility > 1.0e75_dp) return
        call futures_option_terms(market, t, df, status)
        if (status == qf_invalid) return
        if (t < 0) then
            out%status = status
            return
        end if
        root_t = sqrt(t)
        w = volatility*root_t
        if (w > 32.0_dp) return
        if (t > 0 .and. volatility > 0 .and. w < 1.0e-100_dp) return
        out%price = black_price(side, f, strike, df, w)
        out%status = qf_ok
        if (t == 0) out%status = qf_expired
        if (w == 0) then
            if (f /= strike) then
                out%delta = 0.0_dp
                if (side*(f-strike) > 0) out%delta = side*df
                out%gamma = 0.0_dp
                out%vega = 0.0_dp
            else
                ! Intrinsic has a kink. Delta and gamma have no unique values.
                out%vega = df*f*phi0*root_t
            end if
            return
        end if
        u = (f-strike)/max(f,strike)
        if (abs(u) < 1.0e-4_dp) then
            m = u*(1 + abs(u)*(0.5_dp + abs(u)*(1.0_dp/3 + abs(u)/4)))
        else
            m = log(f/strike)
        end if
        d1 = m/w + w/2
        out%delta = side*df*(0.5_dp*erfc(-side*d1/root2))
        phi = phi0*exp(-0.5_dp*d1*d1)
        out%gamma = df*phi/(f*w)
        out%vega = df*(f*phi)*root_t
    end function black76_futures_option

    ! Mixed sides and per-leg volatilities, in caller ordering.
    pure subroutine black76_futures_strip(market, side, strike, volatility, out)
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: strike(:), volatility(:)
        type(black76_result), intent(out) :: out(:)
        real(dp) :: nan

        if (size(side) /= size(strike) .or. size(volatility) /= size(strike) .or. size(out) /= size(strike)) then
            nan = ieee_value(0.0_dp, ieee_quiet_nan)
            out = black76_result(nan, nan, nan, nan, qf_invalid)
            return
        end if
        out = black76_futures_option(market, side, strike, volatility)
    end subroutine black76_futures_strip
end module qf_futures_black76
