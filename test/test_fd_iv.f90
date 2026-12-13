program test_fd_iv
    use iso_fortran_env, only: error_unit,iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,qf_outside_bounds,qf_ill_conditioned,qf_expired,qf_at_lower,qf_at_upper
    use qf_fd
    use qf_fd_iv
    implicit none
    type(cash_dividends) :: schedule
    type(fd_iv_result) :: fit,pair(2)
    type(fd_result) :: quotes(2),bumped
    integer :: status,unit,io,side,early,n,rows,compared,flat
    real(dp) :: time(2),amount(2),s,k,t,r,q,vol,price,delta,gamma,worst
    character(160) :: header

    call make_cash_dividends([.23_dp,.68_dp],[1.5_dp,2._dp],schedule,status)
    call require(status == qf_ok,'build cash schedule')
    quotes = finite_difference_price([qf_call,qf_put],100._dp,[102._dp,105._dp],1._dp,.035_dp,.01_dp, &
        [.24_dp,.32_dp],320,400,dividends=schedule)
    call require(all(quotes%status == qf_ok),'make cash quotes')
    pair = fd_implied_vol([qf_call,qf_put],100._dp,[102._dp,105._dp],1._dp,.035_dp,.01_dp, &
        quotes%price,320,400,dividends=schedule)
    call require(all(pair%status == qf_ok),'elemental American IV')
    call require(maxval(abs(pair%vol-[.24_dp,.32_dp])) < 2.e-9_dp,'same-grid cash round trip')
    call require(maxval(abs(pair%price_error)) < 2.e-9_dp,'same-grid repricing error')
    call require(all(pair%vega > 0) .and. all(pair%vol_uncertainty > 0),'sensitivity diagnostics')
    bumped = finite_difference_price(qf_call,100._dp,102._dp,1._dp,.035_dp,.01_dp,.241_dp,320,400,dividends=schedule)
    call require(abs(pair(1)%vega-(bumped%price-quotes(1)%price)/.001_dp) < .1_dp,'reported FD vega')

    rows = 0
    compared = 0
    flat = 0
    worst = 0
    open(newunit=unit,file='fixtures/cash_quantlib_1_41.csv',action='read',status='old')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=io) side,early,s,k,t,r,q,vol,n,time(1),amount(1),time(2),amount(2),price,delta,gamma
        if (io == iostat_end) exit
        call require(io == 0,'read independent cash price')
        rows = rows+1
        call require(n >= 1 .and. n <= 2,'check schedule size')
        if (early /= 1) cycle
        call make_cash_dividends(time(:n),amount(:n),schedule,status)
        fit = fd_implied_vol(side,s,k,t,r,q,price,480,540,dividends=schedule)
        if (abs(price-fit%zero_vol_price) < 1.e-7_dp) then
            call require(fit%status == fd_iv_flat .or. fit%status == qf_at_lower .or. &
                fit%status == qf_ill_conditioned,'deterministic-price observation does not identify usable IV')
            flat = flat+1
            cycle
        end if
        if (fit%status /= qf_ok) then
            write(error_unit,'(a,i0,2a)') 'Row ',rows,': ',fd_iv_status_name(fit%status)
            write(error_unit,*) vol,fit%vol,price,fit%zero_vol_price,fit%vega,fit%vol_uncertainty
            call require(.false.,'invert independent QuantLib American cash price')
        end if
        worst = max(worst,abs(fit%vol-vol))
        compared = compared+1
    end do
    close(unit)
    call require(rows == 24 .and. compared+flat == 12 .and. compared >= 10,'independent comparison coverage')
    write(*,'(a,i0,a,i0,a,es14.5)') 'Independent QuantLib American quote inversions: ',compared, &
        '; uninformative near deterministic price: ',flat,'; worst volatility difference: ',worst
    call require(worst < .0015_dp,'independent volatility tolerance')

    fit = fd_implied_vol(qf_put,50._dp,100._dp,1._dp,.04_dp,0._dp,50._dp,150,240)
    call require(fit%status == fd_iv_flat .and. ieee_is_nan(fit%vol),'immediate exercise plateau')
    fit = fd_implied_vol(qf_put,50._dp,100._dp,1._dp,.04_dp,0._dp,49._dp,150,240)
    call require(fit%status == qf_outside_bounds,'below American payoff')
    fit = fd_implied_vol(qf_call,100._dp,100._dp,1._dp,.04_dp,0._dp,19._dp,150,240,max_vol=.2_dp)
    call require(fit%status == fd_iv_unbracketed .and. fit%cap_price < 19,'quote outside truncated volatility range')
    fit = fd_implied_vol(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,0._dp,150,240)
    call require(fit%status == qf_at_lower .and. fit%vol == 0,'zero-vol endpoint with positive sensitivity away from zero')
    fit = fd_implied_vol(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,100._dp,150,240)
    call require(fit%status == qf_at_upper .and. ieee_is_nan(fit%vol),'payoff ceiling with no finite solution')
    fit = fd_implied_vol(qf_call,100._dp,100._dp,0._dp,0._dp,0._dp,0._dp,150,240)
    call require(fit%status == qf_expired,'expired option')
    fit = fd_implied_vol(qf_call,100._dp,102._dp,1._dp,.035_dp,.01_dp,quotes(1)%price,320,400,quote_tol=10._dp)
    call require(fit%status == qf_ill_conditioned .and. fit%vol_uncertainty > .01_dp,'material quote uncertainty')
    call make_cash_dividends([.4_dp],[200._dp],schedule,status)
    fit = fd_implied_vol(qf_put,100._dp,100._dp,1._dp,0._dp,0._dp,92._dp,360,420, &
        american=.false.,dividends=schedule)
    call require(fit%status == fd_iv_nonmonotone,'oversize cash jump can make price nonmonotone')
    call make_cash_dividends([1._dp],[2._dp],schedule,status)
    fit = fd_implied_vol(qf_call,100._dp,102._dp,1._dp,.035_dp,.01_dp,quotes(1)%price,320,400,dividends=schedule)
    call require(fit%status == qf_invalid,'invalid pricer input propagated')
    print '(a)', 'FD implied volatility: round trip, external prices, low sensitivity, and status checks passed.'
contains
    subroutine require(ok,context)
        logical, intent(in) :: ok
        character(*), intent(in) :: context
        if (ok) return
        write(error_unit,'(a)') context
        stop 1
    end subroutine require
end program test_fd_iv
