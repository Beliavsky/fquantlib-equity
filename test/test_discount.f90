program test_discount
    use iso_fortran_env, only: iostat_end
    use ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,qf_expired,qf_outside_bounds, &
        bsm_result,iv_result,bsm_price_greeks,bsm_implied_vol
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,discount_point,make_discount_curve,discount_at, &
        curve_before_valuation,curve_beyond_last_pillar,curve_discount_range
    use qf_european_curve, only: curve_option_result,european_curve_price,european_curve_iv
    implicit none
    type(discount_curve) :: curve,extrap,flat,bad
    type(discount_point) :: p,v(2)
    type(curve_option_result) :: value,pair(2)
    type(bsm_result) :: legacy
    type(iv_result) :: iv,old_iv
    integer :: asof,pillars(32),n,ios,u,status,side,extrap_flag,date,cases
    character(10) :: label
    character(250) :: header
    real(dp) :: factors(32),s,k,t,q,vol,disc,refs(5),worst(5),worst_iv,err(5)
    logical :: used_anchor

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
    call make_discount_curve(asof,pillars(2:n),factors(2:n),extrap,status,extrapolate=.true.)
    if (status /= qf_ok) error stop 'implicit anchor'
    v = discount_at(curve,[asof,pillars(2)])
    if (any(v%status /= qf_ok)) error stop 'array evaluation'
    if (v(1)%discount /= 1 .or. v(1)%years /= 0 .or. .not. ieee_is_nan(v(1)%zero_rate)) error stop 'at valuation'
    if (v(2)%discount /= factors(2) .or. v(2)%zero_rate >= 0) error stop 'exact pillar and negative rate'
    p = discount_at(curve,iso_day('2024-03-14'))
    if (abs(p%discount-sqrt(factors(2))) > 2.e-15_dp) error stop 'halfway log interpolation'
    p = discount_at(curve,asof-1)
    if (p%status /= curve_before_valuation) error stop 'past maturity'
    p = discount_at(curve,pillars(n)+1)
    if (p%status /= curve_beyond_last_pillar .or. .not. ieee_is_nan(p%discount)) error stop 'no default extrapolation'
    p = discount_at(bad,asof)
    if (p%status /= qf_invalid) error stop 'uninitialized curve'
    call make_discount_curve(asof,[asof,asof+1],[.999_dp,1._dp],bad,status)
    if (status /= qf_invalid) error stop 'bad valuation anchor'
    call make_discount_curve(asof,[asof+1,asof+1],[.99_dp,.98_dp],bad,status)
    if (status /= qf_invalid) error stop 'duplicate pillar'
    call make_discount_curve(asof,[asof+2,asof+1],[.99_dp,.98_dp],bad,status)
    if (status /= qf_invalid) error stop 'unsorted pillars'
    call make_discount_curve(asof,[asof-1],[.99_dp],bad,status)
    if (status /= qf_invalid) error stop 'past pillar'
    call make_discount_curve(asof,[asof+1],[0._dp],bad,status)
    if (status /= qf_invalid) error stop 'nonpositive factor'
    call make_discount_curve(asof,[asof],[1._dp],bad,status)
    if (status /= qf_invalid) error stop 'no future pillar'
    call make_discount_curve(asof,[asof+1],[.5_dp],bad,status,extrapolate=.true.)
    if (status /= qf_ok) error stop 'steep curve data'
    p = discount_at(bad,asof+1000)
    if (p%status /= curve_discount_range) error stop 'extreme extrapolation must fail numerically'

    worst = 0
    worst_iv = 0
    cases = 0
    open(newunit=u,file='fixtures/discount_quantlib_1_41.csv',action='read',status='old')
    read(u,'(a)') header
    do
        read(u,*,iostat=ios) label,side,s,k,t,q,vol,disc,refs,extrap_flag
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'QuantLib fixture read'
        date = iso_day(label)
        used_anchor = extrap_flag == 0
        if (used_anchor) then
            p = discount_at(curve,date)
            value = european_curve_price(side,s,k,date,q,vol,curve)
            iv = european_curve_iv(side,s,k,date,q,refs(1),curve)
        else
            p = discount_at(extrap,date)
            value = european_curve_price(side,s,k,date,q,vol,extrap)
            iv = european_curve_iv(side,s,k,date,q,refs(1),extrap)
        end if
        if (p%status /= qf_ok .or. value%status /= qf_ok .or. iv%status /= qf_ok) error stop 'QuantLib case status'
        if (abs(p%discount-disc) > 3.e-15_dp .or. abs(p%years-t) > 1.e-15_dp) error stop 'QuantLib discount'
        err = abs([value%price,value%delta,value%gamma,value%vega,value%parallel_rho]-refs)
        worst = max(worst,err)
        worst_iv = max(worst_iv,abs(iv%vol-vol))
        cases = cases+1
    end do
    close(u)
    if (cases /= 96 .or. maxval(worst) > 5.e-10_dp .or. worst_iv > 5.e-11_dp) error stop 'QuantLib agreement'

    call make_discount_curve(asof,pillars(2:n),exp(-.04_dp*actual_365_fixed(asof,pillars(2:n))),flat,status)
    if (status /= qf_ok) error stop 'flat curve'
    date = iso_day('2024-07-03')
    t = actual_365_fixed(asof,date)
    legacy = bsm_price_greeks(qf_call,100._dp,103._dp,t,.04_dp,.025_dp,.24_dp)
    value = european_curve_price(qf_call,100._dp,103._dp,date,.025_dp,.24_dp,flat)
    if (value%status /= qf_ok .or. abs(value%price-legacy%price) > 5.e-13_dp) error stop 'flat price'
    if (abs(value%parallel_rho-legacy%rho) > 5.e-12_dp) error stop 'flat parallel rho'
    old_iv = bsm_implied_vol(qf_call,100._dp,103._dp,t,.04_dp,.025_dp,legacy%price)
    iv = european_curve_iv(qf_call,100._dp,103._dp,date,.025_dp,legacy%price,flat)
    if (iv%status /= old_iv%status .or. abs(iv%vol-old_iv%vol) > 1.e-13_dp) error stop 'flat IV'

    pair = european_curve_price([qf_call,qf_put],100._dp,103._dp,date,.025_dp,.24_dp,curve)
    p = discount_at(curve,date)
    if (any(pair%status /= qf_ok)) error stop 'elemental European prices'
    if (abs(pair(1)%price-pair(2)%price-(100*exp(-.025_dp*t)-103*p%discount)) > 5.e-13_dp) error stop 'curve parity'
    iv = european_curve_iv(qf_put,100._dp,103._dp,asof,.025_dp,3._dp,curve)
    if (iv%status /= qf_expired .or. .not. ieee_is_nan(iv%vol)) error stop 'expiry classification'
    iv = european_curve_iv(qf_call,100._dp,103._dp,date,.025_dp,200._dp,curve)
    if (iv%status /= qf_outside_bounds) error stop 'curve quote bounds'
    iv = european_curve_iv(qf_call,100._dp,103._dp,pillars(n)+1,.025_dp,8._dp,curve)
    if (iv%status /= curve_beyond_last_pillar) error stop 'curve IV beyond last pillar'

    print '(a,i0,a,5(1x,es12.4))', 'Discount curve: ',cases,' QuantLib cases, maximum price/Greek errors:',worst
    print '(a,es12.4)', 'Maximum absolute IV error: ',worst_iv
end program test_discount
