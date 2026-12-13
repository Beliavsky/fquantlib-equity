! Targeted port of QuantLib 1.44 ReplicatingVarianceSwapEngine.
! Copyright (C) 2006 Warren Chou; 2007, 2008 StatPro Italia srl.
! See licenses/quantlib-variance-swap.txt.
module qf_variance_swap
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_outside_bounds
    implicit none
    private
    type, public :: variance_swap_result
        real(dp) :: variance, put_contribution, call_contribution, carry_correction
        integer :: status
    end type variance_swap_result
    public :: variance_swap_weights, replicate_variance_swap, replicate_variance_swap_ql, variance_swap_pv
contains
    ! [h - log(1 + h)] / h, including the limit at h = 0.
    pure elemental function log_remainder_ratio(h) result(v)
        real(dp), intent(in) :: h
        real(dp) :: v

        if (abs(h) < 1.0e-3_dp) then
            v = h*(0.5_dp + h*(-1.0_dp/3 + h*(0.25_dp + h*(-0.2_dp + h/6))))
        else
            v = 1.0_dp - log(1.0_dp + h)/h
        end if
    end function log_remainder_ratio

    pure elemental function log_payoff_slope(x, y, boundary, maturity) result(v)
        real(dp), intent(in) :: x, y, boundary, maturity
        real(dp) :: v, h

        h = (y - x)/x
        if (abs(h) < 1.0e-3_dp) then
            v = abs((x - boundary)/boundary + log_remainder_ratio(h))/x
        else
            v = abs(1.0_dp/boundary - log(y/x)/(y - x))
        end if
        v = 2.0_dp*v/maturity
    end function log_payoff_slope

    ! Both arrays increase; the shared boundary occurs in both arrays.
    pure subroutine variance_swap_weights(maturity, dk, put_strike, call_strike, put_weight, call_weight, status)
        real(dp), intent(in) :: maturity, dk, put_strike(:), call_strike(:)
        real(dp), intent(out) :: put_weight(:), call_weight(:)
        integer, intent(out) :: status
        integer :: np, nc, i
        real(dp) :: boundary, previous, slope, endpoint

        status = qf_invalid
        put_weight = ieee_value(0.0_dp, ieee_quiet_nan)
        call_weight = ieee_value(0.0_dp, ieee_quiet_nan)
        np = size(put_strike)
        nc = size(call_strike)
        if (np == 0 .or. nc == 0 .or. size(put_weight) /= np .or. size(call_weight) /= nc) return
        if (.not. all(ieee_is_finite([maturity, dk]))) return
        if (.not. all(ieee_is_finite(put_strike)) .or. .not. all(ieee_is_finite(call_strike))) return
        ! Conservative numeric domain, not product/model restrictions.
        if (maturity < 1.0e-12_dp .or. maturity > 1.0e12_dp) return
        if (dk < 1.0e-100_dp .or. dk > 1.0e100_dp) return
        if (any(put_strike < 1.0e-100_dp) .or. any(put_strike > 1.0e100_dp)) return
        if (any(call_strike < 1.0e-100_dp) .or. any(call_strike > 1.0e100_dp)) return
        if (any(put_strike(2:) <= put_strike(:np-1)) .or. any(call_strike(2:) <= call_strike(:nc-1))) return
        boundary = put_strike(np)
        if (boundary /= call_strike(1)) return
        endpoint = put_strike(1) - dk
        if (endpoint < 1.0e-100_dp .or. endpoint == put_strike(1)) return
        if (call_strike(nc) + dk == call_strike(nc)) return

        previous = 0.0_dp
        do i = np, 1, -1
            if (i == 1) then
                endpoint = put_strike(1) - dk
            else
                endpoint = put_strike(i-1)
            end if
            slope = log_payoff_slope(put_strike(i), endpoint, boundary, maturity)
            put_weight(i) = slope - previous
            previous = slope
        end do
        previous = 0.0_dp
        do i = 1, nc
            if (i == nc) then
                endpoint = call_strike(nc) + dk
            else
                endpoint = call_strike(i+1)
            end if
            slope = log_payoff_slope(call_strike(i), endpoint, boundary, maturity)
            call_weight(i) = slope - previous
            previous = slope
        end do
        status = qf_ok
    end subroutine variance_swap_weights

    pure function invalid_result() result(out)
        type(variance_swap_result) :: out
        real(dp) :: nan

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = variance_swap_result(nan, nan, nan, nan, qf_invalid)
    end function invalid_result

    ! Native deterministic-carry mode: use the same forward as the option strip.
    ! Premiums are present values; variance and each contribution are annualized.
    pure function replicate_variance_swap(forward, discount, maturity, dk, put_strike, put_price, &
            call_strike, call_price) result(out)
        real(dp), intent(in) :: forward, discount, maturity, dk, put_strike(:), put_price(:)
        real(dp), intent(in) :: call_strike(:), call_price(:)
        type(variance_swap_result) :: out
        real(dp) :: pw(size(put_strike)), cw(size(call_strike)), boundary, h
        integer :: status

        out = invalid_result()
        if (.not. all(ieee_is_finite([forward, discount]))) return
        if (forward < 1.0e-100_dp .or. forward > 1.0e100_dp) return
        if (discount < 1.0e-60_dp .or. discount > 1.0e60_dp) return
        if (size(put_price) /= size(put_strike) .or. size(call_price) /= size(call_strike)) return
        if (.not. all(ieee_is_finite(put_price)) .or. .not. all(ieee_is_finite(call_price))) return
        if (any(put_price < 0.0_dp) .or. any(call_price < 0.0_dp)) return
        if (any(put_price > 1.0e100_dp) .or. any(call_price > 1.0e100_dp)) return
        call variance_swap_weights(maturity, dk, put_strike, call_strike, pw, cw, status)
        if (status /= qf_ok) return

        boundary = call_strike(1)
        h = (forward - boundary)/boundary
        if (abs(h) < 1.0e-3_dp) then
            out%carry_correction = -2.0_dp*h*log_remainder_ratio(h)/maturity
        else
            out%carry_correction = 2.0_dp*(log(forward/boundary) - h)/maturity
        end if
        out%put_contribution = dot_product(pw, put_price)/discount
        out%call_contribution = dot_product(cw, call_price)/discount
        out%variance = out%put_contribution + out%call_contribution + out%carry_correction
        out%status = qf_ok
        if (out%variance < 0.0_dp) out%status = qf_outside_bounds
    end function replicate_variance_swap

    ! QuantLib compatibility: its cash/forward term uses spot / risk-free discount,
    ! even when the supplied premiums were generated with a dividend yield.
    pure function replicate_variance_swap_ql(spot, discount, maturity, dk, put_strike, put_price, &
            call_strike, call_price) result(out)
        real(dp), intent(in) :: spot, discount, maturity, dk, put_strike(:), put_price(:)
        real(dp), intent(in) :: call_strike(:), call_price(:)
        type(variance_swap_result) :: out

        out = invalid_result()
        if (.not. all(ieee_is_finite([spot, discount]))) return
        if (spot < 1.0e-100_dp .or. spot > 1.0e100_dp) return
        if (discount < 1.0e-60_dp .or. discount > 1.0e60_dp) return
        out = replicate_variance_swap(spot/discount, discount, maturity, dk, put_strike, put_price, &
            call_strike, call_price)
    end function replicate_variance_swap_ql

    pure elemental function variance_swap_pv(fair_variance, strike_variance, signed_notional, discount) result(pv)
        real(dp), intent(in) :: fair_variance, strike_variance, signed_notional, discount
        real(dp) :: pv

        pv = discount*signed_notional*(fair_variance - strike_variance)
    end function variance_swap_pv
end module qf_variance_swap
