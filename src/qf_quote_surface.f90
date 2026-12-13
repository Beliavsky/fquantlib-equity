! Build one dated smile using the forward implied by matched European quotes.
module qf_quote_surface
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,iv_result,bsm_implied_vol
    use qf_discount, only: discount_curve,discount_point,discount_at
    use qf_parity, only: parity_pair,parity_result,fit_dated_parity,valid_parity_pair
    use qf_surface, only: smile_slice,butterfly_report,make_smile,check_smile_butterfly,axis_log_moneyness,vol_bad_quotes
    implicit none
    private
    integer, parameter, public :: quote_not_inverted = 29
    type, public :: otm_quote
        integer :: side
        real(dp) :: x
        type(iv_result) :: bid,mid,ask
        logical :: used
    end type otm_quote
    type, public :: dated_quote_smile
        type(parity_result) :: parity
        type(smile_slice) :: smile
        type(butterfly_report) :: butterfly
        type(otm_quote), allocatable :: quotes(:)
        real(dp) :: years
        integer :: status,used_count
    end type dated_quote_smile
    public :: fit_quote_smile
contains
    pure elemental function empty_quote(status) result(out)
        integer, intent(in) :: status
        type(otm_quote) :: out
        real(dp) :: nan
        type(iv_result) :: missing
        nan = ieee_value(0._dp,ieee_quiet_nan)
        missing = iv_result(nan,nan,nan,status)
        out = otm_quote(0,nan,missing,missing,missing,.false.)
    end function empty_quote

    pure elemental function invert_otm_pair(p,spot,market,parity) result(out)
        type(parity_pair), intent(in) :: p
        real(dp), intent(in) :: spot
        type(discount_point), intent(in) :: market
        type(parity_result), intent(in) :: parity
        type(otm_quote) :: out
        real(dp) :: low,high
        out = empty_quote(quote_not_inverted)
        if (market%status /= qf_ok .or. parity%status /= qf_ok) return
        if (.not. valid_parity_pair(p)) return
        out%x = log(p%strike)-log(parity%forward)
        if (abs(out%x) <= 30) out%x = log(p%strike/parity%forward)
        if (p%strike >= parity%forward) then
            out%side = qf_call
            low = p%call_bid
            high = p%call_ask
        else
            out%side = qf_put
            low = p%put_bid
            high = p%put_ask
        end if
        ! Price inversion uses the same maturity-equivalent rate and yield
        ! as the analytic European engine. Do not clamp unroutable prices.
        out%bid = solve(low)
        out%mid = solve(low+(high-low)/2)
        out%ask = solve(high)
        out%used = out%mid%status == qf_ok .and. abs(out%x) <= 30
    contains
        pure function solve(price) result(iv)
            real(dp), intent(in) :: price
            type(iv_result) :: iv
            iv = bsm_implied_vol(out%side,spot,p%strike,market%years,market%zero_rate,parity%zero_yield,price)
        end function solve
    end function invert_otm_pair

    pure function fit_quote_smile(spot,expiry,rates,pairs) result(out)
        real(dp), intent(in) :: spot
        integer, intent(in) :: expiry
        type(discount_curve), intent(in) :: rates
        type(parity_pair), intent(in) :: pairs(:)
        type(dated_quote_smile) :: out
        type(discount_point) :: point
        real(dp), allocatable :: x(:),vol(:)
        integer :: j,m
        point = discount_at(rates,expiry)
        out%parity = fit_dated_parity(spot,expiry,rates,pairs)
        out%years = point%years
        out%status = out%parity%status
        out%used_count = 0
        allocate(out%quotes(size(pairs)))
        out%quotes = empty_quote(quote_not_inverted)
        if (out%status /= qf_ok) return
        out%quotes = invert_otm_pair(pairs,spot,point,out%parity)
        out%used_count = count(out%quotes%used)
        out%status = vol_bad_quotes
        if (out%used_count < 2) return
        allocate(x(out%used_count),vol(out%used_count))
        m = 0
        do j = 1,size(pairs)
            if (.not. out%quotes(j)%used) cycle
            m = m+1
            x(m) = out%quotes(j)%x
            vol(m) = out%quotes(j)%mid%vol
        end do
        call make_smile(point%years,x,vol,axis_log_moneyness,out%smile,out%status)
        if (out%status == qf_ok) out%butterfly = check_smile_butterfly(out%smile)
    end function fit_quote_smile
end module qf_quote_surface
