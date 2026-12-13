program test_dupire
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price,bsm_implied_vol,iv_result
    use qf_ssvi, only: essvi_fit_result,essvi_node,ssvi_parameters,ssvi_price,interpolate_essvi_node,evaluate_ssvi
    use qf_dupire
    implicit none
    real(dp), parameter :: maturities(3)=[.25_dp,.75_dp,1.25_dp]
    real(dp), parameter :: low(3)=[-.38_dp,-.36_dp,-.32_dp], high(3)=[.34_dp,.37_dp,.35_dp]
    real(dp), parameter :: ks(3)=[-.25_dp,0._dp,.25_dp]
    real(dp), parameter :: exact_three(3)=[.2612438239173505_dp,.2281499579964625_dp,.2612438239173505_dp]
    real(dp) :: t,k,strike,err,exact,old_error,times(4),gaps
    type(essvi_fit_result) :: fit
    type(dupire_result) :: value,ref,lhs,rhs
    integer :: i,j

    times=[.25_dp,.50_dp,.75_dp,1.25_dp]
    err=0
    old_error=0
    do i=1,size(times)
        t=times(i)
        do j=1,size(ks)
            k=ks(j)
            strike=forward(t)*exp(k)
            exact=mixture_local(t,k)
            if (i==3 .and. abs(exact-exact_three(j))>1.e-14_dp) error stop 'mixture oracle drift'
            value=dupire_from_strike_variance(mixture_variance,forward,t,strike,.13_dp,1.50_dp,-.5_dp,.5_dp)
            if (value%status/=qf_ok) error stop 'mixture query'
            err=max(err,abs(value%volatility-exact))
            if (i==3) then
                ! Deliberately wrong: a frozen forward bumps time at fixed strike.
                ref=dupire_from_strike_variance(mixture_variance,frozen_forward,t,strike,.13_dp,1.50_dp,-.5_dp,.5_dp)
                if (ref%status/=qf_ok) error stop 'diagnostic fixed-strike query'
                if (j==2 .and. abs(ref%volatility-exact)>2.e-6_dp) error stop 'ATM comparison'
                if (j/=2) old_error=max(old_error,abs(ref%volatility-exact))
            end if
        end do
    end do
    if (err>2.e-6_dp .or. old_error<.01_dp) error stop 'moving-forward time derivative'
    write(*,'(a,2es12.4)') 'Exact mixture: worst correct and illustrative fixed-strike errors ',err,old_error

    fit%status=qf_ok
    fit%theta=[.035_dp,.095_dp,.135_dp]
    fit%rho=[-.75_dp,-.02594437745_dp,-.05_dp]
    fit%eta=.68_dp
    fit%gamma=.28_dp
    gaps=0
    do i=1,4
        t=.25_dp+.2_dp*i
        do j=1,size(ks)
            k=ks(j)
            value=essvi_local_vol(fit,maturities,low,high,t,k)
            if (value%status/=qf_ok .or. value%time_side/=0) error stop 'eSSVI interior'
            ref=dupire_from_strike_variance(essvi_strike_variance,forward,t,forward(t)*exp(k), &
                .25_dp,1.25_dp,-.30_dp,.30_dp)
            if (ref%status/=qf_ok) error stop 'eSSVI numerical cross-check'
            gaps=max(gaps,abs(value%volatility-ref%volatility))
            if (abs(value%total_variance-ref%total_variance)>5.e-14_dp) error stop 'eSSVI interpolant price agreement'
        end do
    end do
    if (gaps>2.e-6_dp) error stop 'eSSVI analytic versus numerical derivatives'
    write(*,'(a,es12.4)') 'eSSVI analytic/numeric derivative comparison max vol gap ',gaps

    value=essvi_local_vol(fit,maturities,low,high,.75_dp,0._dp)
    if (value%status/=dupire_time_knot) error stop 'interior knot requires stated side'
    lhs=essvi_local_vol(fit,maturities,low,high,.75_dp,0._dp,knot_side=-1)
    rhs=essvi_local_vol(fit,maturities,low,high,.75_dp,0._dp,knot_side=1)
    if (lhs%status/=qf_ok .or. rhs%status/=qf_ok .or. lhs%time_side/=-1 .or. rhs%time_side/=1) error stop 'knot sides'
    ! At k=0 the calendar derivative is the ATM variance slope, but
    ! the density factor need not be one on a nonflat smile.
    if (abs(lhs%calendar_derivative-.12_dp)>1.e-14_dp .or. abs(rhs%calendar_derivative-.08_dp)>1.e-14_dp) &
        error stop 'different ATM calendar slopes on either side'
    if (abs(lhs%volatility-rhs%volatility)<.01_dp) error stop 'distinct left/right local vol'
    value=essvi_local_vol(fit,maturities,low,high,.25_dp,0._dp)
    if (value%status/=qf_ok .or. value%time_side/=1) error stop 'first expiry derivative'
    value=essvi_local_vol(fit,maturities,low,high,1.25_dp,0._dp)
    if (value%status/=qf_ok .or. value%time_side/=-1) error stop 'last expiry derivative'
    value=essvi_local_vol(fit,maturities,low,high,.25_dp,-.37_dp)
    if (value%status/=dupire_outside_domain) error stop 'wing not in common expiry domain'
    value=essvi_local_vol(fit,maturities,low,high,.24_dp,0._dp)
    if (value%status/=dupire_outside_domain) error stop 'no pre-first expiry extrapolation'
    value=essvi_local_vol(fit,maturities,low,high,1.26_dp,0._dp)
    if (value%status/=dupire_outside_domain) error stop 'no post-last expiry extrapolation'
    value=essvi_local_vol(fit,maturities,low,high,.25_dp,0._dp,knot_side=-1)
    if (value%status/=dupire_outside_domain) error stop 'no left derivative at first expiry'

    fit%theta=.04_dp*maturities
    fit%rho=0
    fit%eta=0
    value=essvi_local_vol(fit,maturities,low,high,.50_dp,ks(3))
    if (value%status/=qf_ok .or. abs(value%volatility-.2_dp)>1.e-14_dp) error stop 'flat vol limit'
    fit%theta=.04_dp
    value=essvi_local_vol(fit,maturities,low,high,.50_dp,ks(3))
    if (value%status/=qf_ok .or. value%volatility/=0) error stop 'zero time slope must not be floored'

    value=dupire_from_derivatives(0._dp,.12_dp,.04_dp,0._dp,-2._dp)
    if (value%status/=dupire_weak_density .or. .not. ieee_is_nan(value%volatility)) error stop 'reject zero density'
    value=dupire_from_derivatives(0._dp,.12_dp,-.04_dp,0._dp,0._dp)
    if (value%status/=dupire_negative_calendar) error stop 'do not clip negative calendar slope'
    value=dupire_from_strike_variance(mixture_variance,forward,.13_dp,forward(.13_dp),.13_dp,1.50_dp,-.5_dp,.5_dp)
    if (value%status/=dupire_bad_stencil) error stop 'generic exact endpoint'
    value=dupire_from_strike_variance(mixture_variance,forward,.75_dp,forward(.75_dp)*exp(.51_dp), &
        .13_dp,1.50_dp,-.5_dp,.5_dp)
    if (value%status/=dupire_outside_domain) error stop 'generic outside strike'
    value=dupire_from_strike_variance(no_sample,forward,.75_dp,forward(.75_dp),.13_dp,1.50_dp,-.5_dp,.5_dp)
    if (value%status/=dupire_bad_stencil) error stop 'generic invalid sample'

contains
    pure real(dp) function forward(t) result(f)
        real(dp), intent(in) :: t
        f=100*exp(.04_dp*t+.025_dp*t*t)
    end function forward

    pure real(dp) function frozen_forward(t) result(f)
        real(dp), intent(in) :: t
        f=forward(.75_dp)
    end function frozen_forward

    pure real(dp) function no_sample(t,strike) result(w)
        real(dp), intent(in) :: t,strike
        w=ieee_value(0._dp,ieee_quiet_nan)
    end function no_sample

    pure real(dp) function mixture_variance(t,strike) result(w)
        real(dp), intent(in) :: t,strike
        real(dp) :: f,sd1,sd2,price
        integer :: side
        type(iv_result) :: iv
        f=forward(t)
        sd1=sqrt(.04_dp*t)
        sd2=sqrt(.04_dp*min(t,.125_dp)+.36_dp*max(t-.125_dp,0._dp))
        side=merge(qf_call,qf_put,strike>=f)
        price=.9_dp*black_price(side,f,strike,1._dp,sd1)+.1_dp*black_price(side,f,strike,1._dp,sd2)
        ! Set maturity to one with zero rates so annualized vol squared is total variance.
        iv=bsm_implied_vol(side,f,strike,1._dp,0._dp,0._dp,price,quote_tol=1.e-12_dp)
        w=ieee_value(0._dp,ieee_quiet_nan)
        if (iv%status==qf_ok) w=iv%vol**2
    end function mixture_variance

    pure elemental real(dp) function mixture_local(t,k) result(vol)
        real(dp), intent(in) :: t,k
        real(dp) :: w1,w2,d1,d2
        w1=.04_dp*t
        w2=.04_dp*min(t,.125_dp)+.36_dp*max(t-.125_dp,0._dp)
        d1=.9_dp*exp(-.5_dp*(k+w1/2)**2/w1)/sqrt(w1)
        d2=.1_dp*exp(-.5_dp*(k+w2/2)**2/w2)/sqrt(w2)
        vol=sqrt((.04_dp*d1+.36_dp*d2)/(d1+d2))
    end function mixture_local

    pure real(dp) function essvi_strike_variance(t,strike) result(w)
        real(dp), intent(in) :: t,strike
        type(essvi_node) :: node
        type(ssvi_price) :: p
        real(dp) :: alpha
        integer :: left
        left=merge(1,2,t<maturities(2))
        alpha=(t-maturities(left))/(maturities(left+1)-maturities(left))
        node=interpolate_essvi_node(fit,left,alpha)
        p=evaluate_ssvi(ssvi_parameters(node%rho,fit%eta,fit%gamma),node%theta,log(strike/forward(t)))
        w=p%variance
    end function essvi_strike_variance
end program test_dupire
