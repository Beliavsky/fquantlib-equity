program test_curve_fd
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,discount_point,discount_at,make_discount_curve, &
        forward_path,discount_forward_path,curve_beyond_last_pillar
    use qf_dated_cash, only: make_dated_cash_dividends
    use qf_fd, only: fd_result,finite_difference_price,cash_dividends
    use qf_fd_iv, only: fd_iv_result,fd_implied_vol
    use qf_fd_quotes, only: fd_bid_ask_result,fd_quote_iv_triplet,bid_ask_ok
    use qf_fd_refine, only: fd_iv_grid_result,fd_iv_grid_check,grid_compared
    use qf_curve_fd, only: curve_fd_price,curve_fd_iv
    use qf_european_curve, only: european_curve_price,curve_option_result
    implicit none
    type(discount_curve) :: curve,flat,front_negative,front_positive
    type(discount_point) :: rate_point
    type(forward_path) :: path
    type(fd_result) :: value,legacy,other,cases(2)
    type(fd_iv_result) :: fit,old_iv,bid,ask,mid
    type(fd_bid_ask_result) :: band
    type(fd_iv_grid_result) :: refined
    type(curve_option_result) :: control
    type(cash_dividends) :: schedule
    integer :: asof,expiry,days(16),n,u,ios,status,side,american,ex_dates(2),sample_count
    real(dp) :: factors(16),disc,s,k,q,vol,amounts(2),expected(3),worst(3),w,t
    character(10) :: label,ex_label(2)
    character(240) :: header

    asof = iso_day('2024-02-28')
    open(newunit=u,file='fixtures/american_curve_discounts.csv',status='old',action='read')
    read(u,'(a)') header
    n = 0
    do
        read(u,*,iostat=ios) label,disc
        if (ios == iostat_end) exit
        if (ios /= 0 .or. n == size(days)) error stop 'read pillars'
        n = n+1
        days(n) = iso_day(label)
        factors(n) = disc
    end do
    close(u)
    call make_discount_curve(asof,days(:n),factors(:n),curve,status)
    if (status /= qf_ok) error stop 'construct curve'
    call discount_forward_path(curve,days(n-1),path,status)
    if (status /= qf_ok .or. size(path%rates) /= 3) error stop 'forward path shape'
    if (maxval(abs(path%rates-[-.045_dp,.095_dp,.027_dp])) > 1.e-13_dp) error stop 'forward path values'
    call make_discount_curve(asof,days(:n),factors(:n),front_positive,status,extrapolate=.true.)
    call discount_forward_path(front_positive,days(n)+30,path,status)
    if (status /= qf_ok .or. size(path%rates) /= 4) error stop 'terminal extrapolation not a new breakpoint'
    if (abs(path%rates(4)-.06_dp) > 1.e-13_dp) error stop 'terminal forward rate'

    worst = 0
    sample_count = 0
    open(newunit=u,file='fixtures/american_curve_quantlib_1_41.csv',status='old',action='read')
    read(u,'(a)') header
    do
        read(u,*,iostat=ios) side,american,s,k,label,q,vol,n,ex_label(1),amounts(1),ex_label(2),amounts(2),expected
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'read benchmark'
        expiry = iso_day(label)
        ex_dates = iso_day(ex_label)
        call make_dated_cash_dividends(asof,expiry,ex_dates(:n),amounts(:n),schedule,status)
        if (status /= qf_ok) error stop 'dated dividends'
        value = curve_fd_price(side,s,k,expiry,q,vol,curve,900,1400,american == 1,dividends=schedule,concentrated=.true.)
        if (value%status /= qf_ok) error stop 'curve benchmark solve'
        worst = max(worst,abs([value%price,value%delta,value%gamma]-expected))
        sample_count = sample_count+1
        if (n == 0 .and. american == 0) then
            control = european_curve_price(side,s,k,expiry,q,vol,curve)
            if (abs(value%price-control%price) > .003_dp) error stop 'analytic European comparison'
        end if
        if (sample_count == 8) then
            fit = curve_fd_iv(side,s,k,expiry,q,expected(1),curve,400,550,american == 1, &
                dividends=schedule,concentrated=.true.)
            if (fit%status /= qf_ok .or. abs(fit%vol-vol) > .00025_dp) error stop 'independent curve IV'
            call discount_forward_path(curve,expiry,path,status)
            if (status /= qf_ok) error stop 'expected curve path'
            t = actual_365_fixed(asof,expiry)
            rate_point = discount_at(curve,expiry)
            w = rate_point%zero_rate
            call fd_quote_iv_triplet(side,s,k,t,w,q,expected(1)-.01_dp,expected(1)+.01_dp,400,550, &
                mid,band,american == 1,dividends=schedule,concentrated=.true.,rate_path=path)
            if (band%status /= bid_ask_ok .or. mid%status /= qf_ok) error stop 'curve triplet status'
            bid = curve_fd_iv(side,s,k,expiry,q,expected(1)-.01_dp,curve,400,550,american == 1, &
                dividends=schedule,concentrated=.true.)
            ask = curve_fd_iv(side,s,k,expiry,q,expected(1)+.01_dp,curve,400,550,american == 1, &
                dividends=schedule,concentrated=.true.)
            if (abs(mid%vol-fit%vol) > 1.e-12_dp .or. abs(bid%vol-band%bid%vol) > 1.e-12_dp .or. &
                abs(ask%vol-band%ask%vol) > 1.e-12_dp) error stop 'curve quote path propagation'
            if (band%evaluations >= bid%evaluations+ask%evaluations) error stop 'reuse on curve'
            refined = fd_iv_grid_check(side,s,k,t,w,q,expected(1),400,550,american == 1, &
                dividends=schedule,quote_tol=.01_dp,concentrated=.true.,rate_path=path,coarse_fit=mid)
            if (refined%status /= grid_compared) error stop 'curve refinement status'
            fit = curve_fd_iv(side,s,k,expiry,q,expected(1),curve,800,1100,american == 1, &
                dividends=schedule,concentrated=.true.)
            if (abs(refined%fine%vol-fit%vol) > 1.e-12_dp) error stop 'curve fine IV differs'
            legacy = curve_fd_price(side,s,k,expiry,q,mid%vol,curve,400,550,american == 1, &
                dividends=schedule,concentrated=.true.)
            other = curve_fd_price(side,s,k,expiry,q,mid%vol,curve,800,1100,american == 1, &
                dividends=schedule,concentrated=.true.)
            if (abs(refined%price_shift-(other%price-legacy%price)) > 1.e-12_dp) error stop 'curve fixed-vol price shift'

        end if
    end do
    close(u)
    if (sample_count /= 16) error stop 'benchmark count'
    print '(a,3(1x,es12.4))', 'Curve FD: QuantLib max absolute price, delta, gamma errors:',worst
    if (any(worst > [.008_dp,.0009_dp,.0003_dp])) error stop 'QuantLib benchmark errors'

    expiry = asof+365
    call make_discount_curve(asof,days(:5),exp(-.04_dp*actual_365_fixed(asof,days(:5))),flat,status)
    if (status /= qf_ok) error stop 'flat curve'
    call make_dated_cash_dividends(asof,expiry,[asof+90,asof+240],[1.25_dp,2.5_dp],schedule,status)
    if (status /= qf_ok) error stop 'flat case schedule'
    legacy = finite_difference_price(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,.28_dp,180,240,dividends=schedule)
    value = curve_fd_price(qf_put,100._dp,105._dp,expiry,0._dp,.28_dp,flat,180,240,dividends=schedule)
    if (value%status /= qf_ok .or. abs(value%price-legacy%price) > 2.e-11_dp) error stop 'flat pricing'
    old_iv = fd_implied_vol(qf_put,100._dp,105._dp,1._dp,.04_dp,0._dp,legacy%price,180,240,dividends=schedule)
    fit = curve_fd_iv(qf_put,100._dp,105._dp,expiry,0._dp,legacy%price,flat,180,240,dividends=schedule)
    if (fit%status /= old_iv%status .or. abs(fit%vol-old_iv%vol) > 2.e-11_dp) error stop 'flat IV'

    ! The same expiry discount can hide a different optimal exercise date.
    t = 180._dp/365
    w = exp(.2_dp*t)
    call make_discount_curve(asof,[asof+180,expiry],[w,1._dp],front_negative,status)
    if (status /= qf_ok) error stop 'front negative curve'
    call make_discount_curve(asof,[asof+180,expiry],[1/w,1._dp],front_positive,status)
    if (status /= qf_ok) error stop 'front positive curve'
    value = curve_fd_price(qf_put,50._dp,100._dp,expiry,0._dp,0._dp,front_negative,120,200)
    other = curve_fd_price(qf_put,50._dp,100._dp,expiry,0._dp,0._dp,front_positive,120,200)
    if (value%status /= qf_ok .or. other%status /= qf_ok) error stop 'zero volatility'
    if (abs(value%price-(100*w-50)) > 2.e-12_dp .or. abs(other%price-50) > 2.e-12_dp) &
        error stop 'zero-vol exercise choice at nonflat rate knot'

    call make_dated_cash_dividends(asof,expiry,[asof+180],[3._dp],schedule,status)
    value = curve_fd_price(qf_put,50._dp,100._dp,expiry,0._dp,0._dp,front_negative,120,200,dividends=schedule)
    if (value%status /= qf_ok .or. abs(value%price-(103*w-50)) > 2.e-12_dp) error stop 'cash jump at rate knot'
    cases = curve_fd_price(qf_put,[50._dp,51._dp],100._dp,expiry,0._dp,.24_dp,front_negative,120,200,dividends=schedule)
    if (any(cases%status /= qf_ok) .or. cases(1)%price <= 53) error stop 'elemental curve cash price'
    fit = curve_fd_iv(qf_put,50._dp,100._dp,expiry+1,0._dp,52._dp,front_negative,120,200)
    if (fit%status /= curve_beyond_last_pillar) error stop 'IV extrapolation unchecked'
end program test_curve_fd
