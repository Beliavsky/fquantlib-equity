module qf_parity
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_expired
    use qf_discount, only: discount_curve,discount_point,discount_at,curve_status_name
    implicit none
    private
    integer, parameter, public :: parity_no_overlap = 27, parity_no_positive_forward = 28
    real(dp), parameter :: max_amount = 1.e100_dp, min_amount = 1.e-100_dp

    type, public :: parity_pair
        real(dp) :: strike,call_bid,call_ask,put_bid,put_ask
    end type parity_pair
    type, public :: parity_result
        real(dp) :: forward,forward_lower,forward_upper,dividend_factor,zero_yield
        real(dp) :: pv_slack
        integer :: lower_pair,upper_pair,status
    end type parity_result
    public :: fit_parity,fit_dated_parity,valid_parity_pair,parity_status_name
contains
    pure elemental logical function valid_parity_pair(p) result(ok)
        type(parity_pair), intent(in) :: p
        real(dp) :: v(5)
        v = [p%strike,p%call_bid,p%call_ask,p%put_bid,p%put_ask]
        ok = .false.
        if (.not. all(ieee_is_finite(v))) return
        if (minval(v) < 0 .or. maxval(v) > max_amount .or. p%strike < min_amount) return
        ok = p%call_bid <= p%call_ask .and. p%put_bid <= p%put_ask
    end function valid_parity_pair

    pure function fit_parity(spot,years,discount,pairs) result(out)
        real(dp), intent(in) :: spot,years,discount
        type(parity_pair), intent(in) :: pairs(:)
        type(parity_result) :: out
        real(dp) :: nan,lo,hi,lower,upper,kpv,scale,lower_scale,upper_scale,tol,pv
        integer :: j

        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = parity_result(nan,nan,nan,nan,nan,nan,0,0,qf_invalid)
        if (.not. all(ieee_is_finite([spot,years,discount]))) return
        if (spot < min_amount .or. spot > max_amount .or. years < 0 .or. years > 1.e6_dp) return
        if (discount < min_amount .or. discount > max_amount .or. size(pairs) == 0) return
        if (.not. all(valid_parity_pair(pairs))) return
        if (any(pairs(2:)%strike <= pairs(:size(pairs)-1)%strike)) return
        if (years == 0) then
            out%status = qf_expired
            return
        end if
        if (years < 1.e-16_dp) return

        ! Intersect intervals in prepaid-forward (present-value) units.
        lower = -huge(0._dp)
        upper = huge(0._dp)
        lower_scale = 0
        upper_scale = 0
        do j = 1,size(pairs)
            associate(p => pairs(j))
                kpv = discount*p%strike
                lo = kpv+(p%call_bid-p%put_ask)
                hi = kpv+(p%call_ask-p%put_bid)
                scale = max(kpv,p%call_ask,p%put_ask)
            end associate
            if (lo > lower) then
                lower = lo
                lower_scale = scale
                out%lower_pair = j
            end if
            if (hi < upper) then
                upper = hi
                upper_scale = scale
                out%upper_pair = j
            end if
        end do
        out%forward_lower = lower/discount
        out%forward_upper = upper/discount
        tol = 32*epsilon(0._dp)*max(lower_scale,upper_scale)
        out%pv_slack = 0
        if (lower-upper > tol) then
            out%pv_slack = (lower-upper)/2
            out%status = parity_no_overlap
            return
        end if
        if (upper <= 0) then
            out%status = parity_no_positive_forward
            return
        end if
        if (lower > upper) then
            ! Locked quotes can disagree by arithmetic roundoff alone.
            lower = upper+(lower-upper)/2
            upper = lower
            out%forward_lower = lower/discount
            out%forward_upper = upper/discount
        end if
        lower = max(0._dp,lower)
        out%forward_lower = lower/discount
        pv = lower+(upper-lower)/2
        out%dividend_factor = pv/spot
        if (out%dividend_factor < min_amount .or. out%dividend_factor > max_amount) then
            out%dividend_factor = nan
            out%status = qf_invalid
            return
        end if
        out%forward = pv/discount
        out%zero_yield = -log(out%dividend_factor)/years
        out%status = qf_ok
    end function fit_parity

    pure function fit_dated_parity(spot,expiry,rate_curve,pairs) result(out)
        real(dp), intent(in) :: spot
        integer, intent(in) :: expiry
        type(discount_curve), intent(in) :: rate_curve
        type(parity_pair), intent(in) :: pairs(:)
        type(parity_result) :: out
        type(discount_point) :: point
        real(dp) :: nan

        point = discount_at(rate_curve,expiry)
        if (point%status /= qf_ok) then
            nan = ieee_value(0._dp,ieee_quiet_nan)
            out = parity_result(nan,nan,nan,nan,nan,nan,0,0,point%status)
            return
        end if
        out = fit_parity(spot,point%years,point%discount,pairs)
    end function fit_dated_parity

    pure function parity_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(parity_no_overlap)
            name = 'no_parity_overlap'
        case(parity_no_positive_forward)
            name = 'no_positive_forward'
        case default
            name = curve_status_name(status)
        end select
    end function parity_status_name
end module qf_parity
