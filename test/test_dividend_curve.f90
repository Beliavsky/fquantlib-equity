program test_dividend_curve
    use iso_fortran_env, only: iostat_end
    use ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,qf_expired,qf_outside_bounds, &
        iv_result
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,discount_point,make_discount_curve,discount_at, &
        curve_beyond_last_pillar,curve_valuation_mismatch
    use qf_european_curve, only: curve_option_result,european_curve_price,european_curve_iv
    implicit none
    type(discount_curve) :: curve,yields,flat,bad
    type(discount_point) :: v(2)
    type(curve_option_result) :: value,pair(2),scalar
    type(iv_result) :: iv,old_iv
    integer :: asof,pillars(32),n,ios,u,status,side,date,cases
    character(10) :: label
    character(250) :: header
    real(dp) :: factors(32),s,k,t,vol,disc,div_factor,parity,refs(5),worst(5),worst_iv,err(5)


    asof = iso_day('2024-02-28')
    open(newunit=u,file='fixtures/example_discount_factors.csv',action='read',status='old')
    read(u,'(a)') header
    n = 0
    do
        read(u,*,iostat=ios) label,disc
        if (ios == iostat_end) exit
        if (ios /= 0 .or. n == size(pillars)) error stop 'curve fixture read'
        n = n+1
        pillars(n) = iso_day(label)
        factors(n) = disc
    end do
    close(u)
    call make_discount_curve(asof,pillars(:n),factors(:n),curve,status)
    if (status /= qf_ok) error stop 'construct curve'
    open(newunit=u,file='fixtures/example_dividend_factors.csv',action='read',status='old')
    read(u,'(a)') header
    n = 0
    do
        read(u,*,iostat=ios) label,disc
        if (ios == iostat_end) exit
        if (ios /= 0 .or. n == size(pillars)) error stop 'yield fixture read'
        n = n+1
        pillars(n) = iso_day(label)
        factors(n) = disc
    end do
    close(u)
    call make_discount_curve(asof,pillars(2:n),factors(2:n),yields,status,extrapolate=.true.)
    if (status /= qf_ok) error stop 'dividend curve'
    parity = 0
    worst = 0
    worst_iv = 0
    cases = 0
    open(newunit=u,file='fixtures/dividend_curve_quantlib_1_41.csv',action='read',status='old')
    read(u,'(a)') header
    do
        read(u,*,iostat=ios) label,side,s,k,t,vol,disc,div_factor,refs
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'QuantLib fixture read'
        date = iso_day(label)
        v = [discount_at(curve,date),discount_at(yields,date)]
        value = european_curve_price(side,s,k,date,yields,vol,curve)
        iv = european_curve_iv(side,s,k,date,yields,refs(1),curve)
        if (any(v%status /= qf_ok) .or. value%status /= qf_ok .or. iv%status /= qf_ok) error stop 'QuantLib case status'
        if (any(abs(v%discount-[disc,div_factor]) > 3.e-15_dp)) error stop 'QuantLib curve factors'
        if (any(abs(v%years-t) > 1.e-15_dp)) error stop 'curve years'
        pair = european_curve_price([qf_call,qf_put],s,k,date,yields,vol,curve)
        if (any(pair%status /= qf_ok)) error stop 'elemental European prices'
        parity = max(parity,abs(pair(1)%price-pair(2)%price-(s*v(2)%discount-k*v(1)%discount)))
        err = abs([value%price,value%delta,value%gamma,value%vega,value%parallel_rho]-refs)
        worst = max(worst,err)
        worst_iv = max(worst_iv,abs(iv%vol-vol))
        cases = cases+1
    end do
    close(u)
    if (cases /= 96 .or. maxval(worst) > 5.e-10_dp .or. worst_iv > 5.e-11_dp) error stop 'QuantLib agreement'

    call make_discount_curve(asof,pillars(2:n),exp(-.025_dp*actual_365_fixed(asof,pillars(2:n))),flat,status)
    if (status /= qf_ok) error stop 'flat curve'
    date = iso_day('2024-07-03')

    scalar = european_curve_price(qf_call,100._dp,103._dp,date,q=.025_dp,vol=.24_dp,curve=curve)
    value = european_curve_price(qf_call,100._dp,103._dp,date,dividend_curve=flat,vol=.24_dp,curve=curve)
    if (value%status /= qf_ok .or. scalar%status /= qf_ok) error stop 'flat yield status'
    if (abs(value%price-scalar%price) > 5.e-13_dp) error stop 'flat yield price'
    old_iv = european_curve_iv(qf_call,100._dp,103._dp,date,.025_dp,scalar%price,curve)
    iv = european_curve_iv(qf_call,100._dp,103._dp,date,flat,scalar%price,curve,quote_tol=0._dp)
    if (iv%status /= qf_ok .or. old_iv%status /= qf_ok .or. abs(iv%vol-old_iv%vol) > 5.e-13_dp) error stop 'flat yield IV'
    if (parity > 5.e-13_dp) error stop 'two-curve put-call parity'

    value = european_curve_price(qf_put,100._dp,103._dp,asof,yields,.24_dp,curve)
    if (value%status /= qf_ok .or. value%price /= 3) error stop 'at-expiry price'
    iv = european_curve_iv(qf_put,100._dp,103._dp,asof,yields,3._dp,curve)
    if (iv%status /= qf_expired .or. .not. ieee_is_nan(iv%vol)) error stop 'at-expiry IV'
    iv = european_curve_iv(qf_call,100._dp,103._dp,date,yields,200._dp,curve)
    if (iv%status /= qf_outside_bounds) error stop 'two-curve quote bounds'
    value = european_curve_price(qf_put,100._dp,103._dp,date,bad,.24_dp,curve)
    if (value%status /= qf_invalid .or. .not. ieee_is_nan(value%price)) error stop 'invalid dividend curve'
    call make_discount_curve(asof+1,[date],[.97_dp],bad,status)
    if (status /= qf_ok) error stop 'offset valuation fixture'
    value = european_curve_price(qf_put,100._dp,103._dp,date,bad,.24_dp,curve)
    iv = european_curve_iv(qf_put,100._dp,103._dp,date,bad,8._dp,curve)
    if (value%status /= curve_valuation_mismatch .or. iv%status /= curve_valuation_mismatch) &
        error stop 'valuation mismatch'
    call make_discount_curve(asof,pillars(2:n),factors(2:n),bad,status)
    if (status /= qf_ok) error stop 'non-extrapolating dividend curve'
    iv = european_curve_iv(qf_call,100._dp,103._dp,pillars(n)+1,bad,8._dp,curve)
    if (iv%status /= curve_beyond_last_pillar .or. .not. ieee_is_nan(iv%vol)) error stop 'dividend extrapolation disabled'

    print '(a,i0,a,5(1x,es12.4))', 'Two curves: ',cases,' QuantLib cases, maximum price/Greek errors:',worst
    print '(a,es12.4,a,es12.4)', 'Maximum IV error: ',worst_iv,', parity residual: ',parity
end program test_dividend_curve
