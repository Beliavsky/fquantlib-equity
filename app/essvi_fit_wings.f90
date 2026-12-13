! Analytic eSSVI quote replay, deliberately separate from the PDE harness.
program essvi_fit_wings
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_ok,qf_no_convergence,qf_call,qf_put,black_price
    use qf_ssvi, only: essvi_fit_result,ssvi_price,fit_essvi_prices,evaluate_essvi,max_ssvi_expiries,max_ssvi_knots
    implicit none
    type(essvi_fit_result) :: fit
    type(ssvi_price) :: value
    integer :: ne,i,j,n(max_ssvi_expiries),p,ios,side,st,nqueries,prior
    real(dp) :: t(max_ssvi_expiries),f(max_ssvi_expiries),df(max_ssvi_expiries),pv(max_ssvi_expiries)
    real(dp) :: x(max_ssvi_knots),c(max_ssvi_knots),k,v,price
    if (command_argument_count()/=0) error stop 'Input panel is read from stdin'
    read(*,*,iostat=ios) ne
    if (ios/=0) error stop 'Expected number of expiries'
    if (ne<2.or.ne>max_ssvi_expiries) error stop 'Invalid expiry count'
    p=0
    prior=0
    do i=1,ne
        read(*,*,iostat=ios) n(i),t(i),f(i),df(i)
        if (ios/=0) error stop 'Expected N_TRAIN YEARS FORWARD DISCOUNT'
        if (n(i)<3.or.n(i)>max_ssvi_knots-p) error stop 'Invalid training count'
        if (.not.all(ieee_is_finite([t(i),f(i),df(i)]))) error stop 'Nonfinite slice'
        if (t(i)<1.e-6_dp.or.t(i)>50.or.f(i)<1.e-30_dp.or.f(i)>1.e30_dp.or.df(i)<1.e-12_dp.or.df(i)>100) &
            error stop 'Invalid slice'
        if (prior>0) then
            if (t(i)<=t(prior)) error stop 'Expiries must increase'
        end if
        pv(i)=f(i)*df(i)
        prior=i
        do j=1,n(i)
            read(*,*,iostat=ios) k,v
            if (ios/=0) error stop 'Expected STRIKE MARKET_BLACK_IV'
            if (.not.all(ieee_is_finite([k,v]))) error stop 'Nonfinite training quote'
            if (min(k,v)<=0.or.v>5.or.k<1.e-60_dp.or.k>1.e60_dp) error stop 'Invalid training quote'
            x(p+j)=log(k/f(i))
            c(p+j)=black_price(qf_call,1._dp,k/f(i),1._dp,v*sqrt(t(i)))
        end do
        p=p+n(i)
    end do
    ! Queries follow all training data and are not passed into the fit.
    fit=fit_essvi_prices(n(:ne),x(:p),c(:p),pv(:ne))
    st=fit%status
    if (st==qf_ok.and..not.fit%converged) st=qf_no_convergence
    print '(a,i0,a,i0,a,es24.16e3)', '# essvi,',st,',',merge(1,0,fit%used_shared_skew),',',fit%rms
    print '(a)', 'slice,side,strike,price,status'
    read(*,*,iostat=ios) nqueries
    if (ios/=0) error stop 'Expected query count'
    if (nqueries<1.or.nqueries>65536) error stop 'Invalid query count'
    do j=1,nqueries
        read(*,*,iostat=ios) i,side,k
        if (ios/=0) error stop 'Expected SLICE SIDE STRIKE'
        if (i<1.or.i>ne.or.(side/=qf_call.and.side/=qf_put)) error stop 'Invalid query slice or side'
        if (.not.ieee_is_finite(k)) error stop 'Nonfinite query strike'
        if (k<1.e-60_dp.or.k>1.e60_dp) error stop 'Invalid query strike'
        price=ieee_value(0._dp,ieee_quiet_nan)
        ios=st
        if (st==qf_ok) then
            value=evaluate_essvi(fit,i,log(k/f(i)))
            ios=value%status
            if (ios==qf_ok) price=pv(i)*merge(value%normalized_put,value%normalized_call,side==qf_put)
        end if
        print '(i0,a,i0,2(a,es24.16e3),a,i0)',i,',',side,',',k,',',price,',',ios
    end do
end program
