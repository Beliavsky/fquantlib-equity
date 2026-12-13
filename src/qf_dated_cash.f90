module qf_dated_cash
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_invalid
    use qf_cash, only: cash_dividends,make_cash_dividends,max_cash_events
    use qf_dates, only: valid_day,actual_365_fixed
    implicit none
    private
    integer, parameter, public :: dated_cash_on_valuation = 21, dated_cash_on_expiry = 22
    public :: make_dated_cash_dividends
contains
    pure subroutine make_dated_cash_dividends(valuation,expiry,ex_dates,cash,schedule,status)
        integer, intent(in) :: valuation,expiry,ex_dates(:)
        real(dp), intent(in) :: cash(:)
        type(cash_dividends), intent(out) :: schedule
        integer, intent(out) :: status
        logical :: in_life(max_cash_events)
        integer :: n

        n = size(ex_dates)
        status = qf_invalid
        if (n /= size(cash) .or. n > max_cash_events) return
        if (.not. valid_day(valuation) .or. .not. valid_day(expiry) .or. expiry < valuation) return
        if (.not. all(valid_day(ex_dates)) .or. .not. all(ieee_is_finite(cash))) return
        if (any(cash < 0) .or. any(cash > 1.e100_dp)) return
        if (n > 1) then
            if (any(ex_dates(2:) <= ex_dates(:n-1))) return
        end if
        ! Without times of day, a cash jump cannot be sequenced on either
        ! boundary. Reject it even if the quoted cash amount is zero.
        if (any(ex_dates == valuation)) then
            status = dated_cash_on_valuation
            return
        end if
        if (any(ex_dates == expiry)) then
            status = dated_cash_on_expiry
            return
        end if
        in_life(:n) = ex_dates > valuation .and. ex_dates < expiry
        call make_cash_dividends(actual_365_fixed(valuation,pack(ex_dates,in_life(:n))),pack(cash,in_life(:n)),schedule,status)
    end subroutine make_dated_cash_dividends
end module qf_dated_cash
