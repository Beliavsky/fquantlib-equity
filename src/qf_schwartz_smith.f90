! Curve-anchored risk-neutral log-futures dynamics with Schwartz--Smith loadings.
! Reference: Schwartz and Smith (2000), doi:10.1287/mnsc.46.7.893.12034.
module qf_schwartz_smith
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use qf_dates, only: actual_365_fixed, valid_day
    use qf_equity, only: dp, qf_invalid, qf_ok, qf_expired, black_price
    use qf_futures_black76, only: futures_option_market, black76_result, black76_futures_option
    use qf_futures_market, only: futures_option_terms
    use qf_futures_spread, only: futures_spread_market, kirk_spread_result, kirk_futures_spread_strip
    implicit none
    private
    type, public :: schwartz_smith_model
        real(dp) :: mean_reversion, short_volatility, long_volatility, factor_correlation
    end type schwartz_smith_model
    type, public :: schwartz_smith_pair_result
        real(dp) :: first_stddev, second_stddev, log_covariance, log_correlation, exchange_stddev
        integer :: status
    end type schwartz_smith_pair_result
    type :: dated_vols
        real(dp) :: first, second, correlation, exchange_stddev
        integer :: status
    end type dated_vols
    public :: schwartz_smith_pair, schwartz_smith_futures_option, schwartz_smith_spread_strip
contains
    pure elemental function valid_model(model) result(ok)
        type(schwartz_smith_model), intent(in) :: model
        logical :: ok

        ok = .false.
        if (.not. all(ieee_is_finite([model%mean_reversion, model%short_volatility, model%long_volatility, &
            model%factor_correlation]))) return
        ok = model%mean_reversion >= 0.0_dp .and. model%mean_reversion <= 1.0e6_dp .and. &
            min(model%short_volatility, model%long_volatility) >= 0.0_dp .and. &
            max(model%short_volatility, model%long_volatility) <= 1.0e6_dp .and. abs(model%factor_correlation) <= 1.0_dp
    end function valid_model

    pure elemental function mean_exp(x) result(m)
        real(dp), intent(in) :: x
        real(dp) :: m
        integer :: n

        if (x < 0.125_dp) then
            m = 1.0_dp
            do n = 11, 2, -1
                m = 1.0_dp-x*m/n
            end do
        else
            m = (1.0_dp-exp(-x))/x
        end if
    end function mean_exp

    pure elemental function variance_exp(x, m) result(v)
        real(dp), intent(in) :: x, m
        real(dp) :: v

        if (x < 0.025_dp) then
            ! Variance of exp(-x*U), U uniform [0,1]. Avoid subtracting near-unity moments.
            v = x*x*(1.0_dp/12-x*(1.0_dp/12-x*(17.0_dp/360-x*(7.0_dp/360 &
                -x*(43.0_dp/6720-x*(107.0_dp/60480-x*(769.0_dp/1814400-x*163.0_dp/1814400)))))))
        else
            v = max(0.0_dp, mean_exp(2*x)-m*m)
        end if
    end function variance_exp

    pure function loading(model, t, gap) result(a)
        type(schwartz_smith_model), intent(in) :: model
        real(dp), intent(in) :: t, gap
        real(dp) :: a(3)
        real(dp) :: short, m, x, rho

        x = model%mean_reversion*t
        m = mean_exp(x)
        short = model%short_volatility*exp(-model%mean_reversion*gap)
        rho = model%factor_correlation
        ! Orthonormal decomposition: average short loading, independent long shock,
        ! and the time-varying part of the short loading.
        a = sqrt(t)*[short*m+rho*model%long_volatility, &
            sqrt((1-rho)*(1+rho))*model%long_volatility, short*sqrt(variance_exp(x, m))]
    end function loading

    ! Integrated log covariance over the option horizon; delivery times are measured
    ! from the same valuation origin. Reuse one model across all contracts.
    pure elemental function schwartz_smith_pair(model, option_time, first_delivery, second_delivery) result(out)
        type(schwartz_smith_model), intent(in) :: model
        real(dp), intent(in) :: option_time, first_delivery, second_delivery
        type(schwartz_smith_pair_result) :: out
        real(dp) :: a(3), b(3), nan, gap_x, m2

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = schwartz_smith_pair_result(nan, nan, nan, nan, nan, qf_invalid)
        if (.not. valid_model(model)) return
        if (.not. all(ieee_is_finite([option_time, first_delivery, second_delivery]))) return
        if (option_time < 0.0_dp .or. min(first_delivery, second_delivery) < option_time) return
        if (max(first_delivery, second_delivery) > 1.0e6_dp) return
        a = loading(model, option_time, first_delivery-option_time)
        b = loading(model, option_time, second_delivery-option_time)
        out%first_stddev = norm2(a)
        out%second_stddev = norm2(b)
        out%log_covariance = dot_product(a, b)
        gap_x = model%mean_reversion*abs(second_delivery-first_delivery)
        m2 = mean_exp(2*model%mean_reversion*option_time)
        ! The long factor cancels. Evaluate the short-loading difference without
        ! subtracting two spot loadings or rounding a near-unit correlation.
        out%exchange_stddev = model%short_volatility*sqrt(option_time*m2) * &
            exp(-model%mean_reversion*(min(first_delivery, second_delivery)-option_time))*gap_x*mean_exp(gap_x)
        ! When a leg has no random component, correlation has no effect on pricing.
        out%log_correlation = 0.0_dp
        if (min(out%first_stddev, out%second_stddev) > 0.0_dp) then
            if (all(a == b)) then
                out%log_correlation = 1.0_dp
            else
                out%log_correlation = max(-1.0_dp, min(1.0_dp, &
                    dot_product(a/out%first_stddev, b/out%second_stddev)))
            end if
        end if
        out%status = qf_ok
    end function schwartz_smith_pair

    pure elemental function pricing_vols(model, today, expiry, first_delivery, second_delivery) result(out)
        type(schwartz_smith_model), intent(in) :: model
        integer, intent(in) :: today, expiry, first_delivery, second_delivery
        type(dated_vols) :: out
        type(schwartz_smith_pair_result) :: pair
        real(dp) :: t

        out = dated_vols(0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, qf_invalid)
        if (.not. valid_model(model)) return
        if (.not. valid_day(today) .or. .not. valid_day(expiry) .or. &
            .not. valid_day(first_delivery) .or. .not. valid_day(second_delivery)) return
        if (expiry > min(first_delivery, second_delivery)) return
        t = actual_365_fixed(today, expiry)
        if (t <= 0.0_dp) then
            out%status = qf_expired
            return
        end if
        pair = schwartz_smith_pair(model, t, actual_365_fixed(today, first_delivery), &
            actual_365_fixed(today, second_delivery))
        if (pair%status /= qf_ok) return
        out = dated_vols(pair%first_stddev/sqrt(t), pair%second_stddev/sqrt(t), pair%log_correlation, &
            pair%exchange_stddev, pair%status)
    end function pricing_vols

    pure elemental function schwartz_smith_futures_option(model, market, side, strike) result(out)
        type(schwartz_smith_model), intent(in) :: model
        type(futures_option_market), intent(in) :: market
        integer, intent(in) :: side
        real(dp), intent(in) :: strike
        type(black76_result) :: out
        type(dated_vols) :: factors
        real(dp) :: nan

        factors = pricing_vols(model, market%valuation_day, market%option_expiry_day, &
            market%futures_maturity_day, market%futures_maturity_day)
        if (factors%status == qf_invalid) then
            nan = ieee_value(0.0_dp, ieee_quiet_nan)
            out = black76_result(nan, nan, nan, nan, qf_invalid)
            return
        end if
        out = black76_futures_option(market, side, strike, factors%first)
    end function schwartz_smith_futures_option

    pure subroutine schwartz_smith_spread_strip(model, market, side, strike, out)
        type(schwartz_smith_model), intent(in) :: model
        type(futures_spread_market), intent(in) :: market
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: strike(:)
        type(kirk_spread_result), intent(out) :: out(:)
        type(dated_vols) :: factors
        type(futures_option_market) :: first_leg
        real(dp) :: nan, t, df
        integer :: i, status

        factors = pricing_vols(model, market%valuation_day, market%option_expiry_day, &
            market%first_maturity_day, market%second_maturity_day)
        if (factors%status == qf_invalid) then
            nan = ieee_value(0.0_dp, ieee_quiet_nan)
            out = kirk_spread_result(nan, nan, qf_invalid)
            return
        end if
        call kirk_futures_spread_strip(market, factors%first, factors%second, &
            factors%correlation, side, strike, out)
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) return
        if (factors%status /= qf_ok) return
        first_leg = futures_option_market(market%valuation_day, market%option_expiry_day, market%first_maturity_day, &
            market%margining, market%first_price, market%expiry_discount)
        call futures_option_terms(first_leg, t, df, status)
        if (status /= qf_ok) return
        ! Use the loading difference directly for exchange options; covariance
        ! subtraction can erase the variance of almost identical contracts.
        do i = 1, size(out)
            if (out(i)%status /= qf_ok .or. strike(i) /= 0.0_dp) cycle
            out(i)%price = black_price(side(i), market%first_price, market%second_price, df, factors%exchange_stddev)
            out(i)%effective_stddev = factors%exchange_stddev
            if (.not. ieee_is_finite(out(i)%price)) out(i)%status = qf_invalid
        end do
    end subroutine schwartz_smith_spread_strip
end module qf_schwartz_smith
