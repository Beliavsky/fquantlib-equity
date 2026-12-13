program test_hybrid_hw_cash
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan,hybrid_hw_bermudan_strip,hybrid_hw_bermudan_result
    implicit none
    type(hybrid_hw_model) :: m
    type(exercise_schedule) :: date,empty,two
    type(cash_dividends) :: jumps,zero
    type(hybrid_hw_bermudan_result) :: x(2),before_x(2),after_x(2),b
    integer, parameter :: sides(2)=[qf_call,qf_put]
    real(dp), parameter :: fd(2)=[12.695315366303646_dp,18.25316054760195_dp]
    real(dp) :: s,k(2),t1,vol,d,ref(2,2),ref_eu(2),worst,pair_max
    integer :: st,i,j,side,before,u
    call make_exercise_schedule([real(dp)::],empty,st)
    if (st/=qf_ok) error stop 'empty dates'
    open(newunit=u,file='fixtures/hybrid_hw_cash_quadrature.csv',status='old',action='read')
    read(u,*)
    do i=1,2
        do j=1,2
            read(u,*) s,k(i),t1,m%forward_time,m%risk_free,m%dividend_yield,vol, &
                m%rates%mean_reversion,m%rates%rate_vol,m%stock_rate_correlation,d,side,before,ref_eu(i),ref(i,j)
            if (side/=sides(i) .or. before/=j-1) error stop 'fixture order'
        end do
    end do
    close(u)
    m%equity=heston_parameters(vol**2,1._dp,vol**2,0._dp,-.3_dp)
    call make_exercise_schedule([t1],date,st)
    if (st/=qf_ok) error stop 'one date'
    call make_cash_dividends([t1],[d],jumps,st)
    if (st/=qf_ok) error stop 'one drop'
    before_x=hybrid_hw_bermudan_strip(sides,s,k,m,date,36000,115000,32,809,jumps,exercise_before_cash=.true.)
    after_x=hybrid_hw_bermudan_strip(sides,s,k,m,date,36000,115000,32,809,jumps,exercise_before_cash=.false.)
    if (any(before_x%status/=qf_ok) .or. any(after_x%status/=qf_ok)) error stop 'cash simulation'
    if (any(before_x%european/=after_x%european)) error stop 'European payoff may not change with early convention'
    worst=max(maxval(abs(before_x%price-ref(:,2))),maxval(abs(after_x%price-ref(:,1))))
    pair_max=max(maxval(abs(before_x%premium-(ref(:,2)-ref_eu))),maxval(abs(after_x%premium-(ref(:,1)-ref_eu))))
    print '(a,4f12.6)', 'Call before/after, put before/after: ',before_x(1)%price,after_x(1)%price, &
        before_x(2)%price,after_x(2)%price
    print '(a,2f12.6)', 'Gaussian quadrature max gaps: price / premium ',worst,pair_max
    if (any(abs(before_x%premium-(ref(:,2)-ref_eu))>4*before_x%premium_error+.035_dp)) error stop 'pre-div premium'
    if (any(abs(after_x%premium-(ref(:,1)-ref_eu))>4*after_x%premium_error+.035_dp)) error stop 'post-div premium'
    if (any(abs(before_x%price-ref(:,2))>4*before_x%standard_error+.035_dp)) error stop 'pre-div price'
    if (any(abs(after_x%price-ref(:,1))>4*after_x%standard_error+.035_dp)) error stop 'post-div price'
    if (before_x(1)%price-after_x(1)%price<2 .or. after_x(2)%price-before_x(2)%price<.5_dp) error stop 'event order'
    call make_cash_dividends([t1],[0._dp],zero,st)
    x=hybrid_hw_bermudan_strip(sides,s,k,m,date,1024,4096,16,51,zero,exercise_before_cash=.true.)
    before_x=hybrid_hw_bermudan_strip(sides,s,k,m,date,1024,4096,16,51)
    if (any(x%price/=before_x%price) .or. any(x%premium/=before_x%premium)) error stop 'empty cash equivalence'
    x=hybrid_hw_bermudan_strip(sides,s,k,m,empty,0,24000,24,809,jumps)
    if (any(x%status/=qf_ok) .or. any(x%early_fraction/=0) .or. any(x%premium/=0)) error stop 'cash European-only'
    if (any(abs(x%price-ref_eu)>4*x%standard_error)) error stop 'cash European limit'

    m%equity=heston_parameters(0._dp,0._dp,0._dp,0._dp,0._dp)
    m%rates%rate_vol=0
    m%risk_free=0
    m%dividend_yield=0
    m%stock_rate_correlation=0
    m%forward_time=1.25_dp
    call make_cash_dividends([1.25_dp],[10._dp],jumps,st)
    x=hybrid_hw_bermudan_strip(sides,50._dp,[45._dp,45._dp],m,empty,0,16,8,14,jumps)
    before_x=hybrid_hw_bermudan_strip(sides,50._dp,[45._dp,45._dp],m,empty,0,16,8,14,jumps,expiry_before_cash=.true.)
    if (any(x%status/=qf_ok) .or. any(before_x%status/=qf_ok)) error stop 'expiry cash status'
    if (any(abs(x%price-[0._dp,5._dp])>1.e-12_dp) .or. &
        any(abs(before_x%price-[5._dp,0._dp])>1.e-12_dp)) error stop 'expiry cash before/after'
    call make_cash_dividends([.5_dp,1._dp],[75._dp,4._dp],jumps,st)
    x=hybrid_hw_bermudan_strip(sides,50._dp,[45._dp,45._dp],m,empty,0,16,8,14,jumps)
    if (any(x%status/=qf_ok) .or. any(abs(x%price-[0._dp,45._dp])>1.e-12_dp)) error stop 'absorbing zero'
    call make_cash_dividends([1.5_dp],[10._dp],jumps,st)
    b=hybrid_hw_bermudan(qf_call,50._dp,45._dp,m,empty,0,16,8,14,jumps)
    if (b%status/=qf_invalid) error stop 'cash beyond maturity'

    m=hybrid_hw_model(heston_parameters(.04_dp,1.3_dp,.045_dp,.34_dp,-.45_dp), &
        heston_hw_rate_parameters(.15_dp,0._dp),.06_dp,.05_dp,0._dp,2._dp)
    call make_exercise_schedule([183._dp/365,1._dp],two,st)
    call make_cash_dividends([183._dp/365,480._dp/365],[8._dp,5._dp],jumps,st)
    x=hybrid_hw_bermudan_strip(sides,100._dp,[90._dp,105._dp],m,two,50000,140000,120,555,jumps,exercise_before_cash=.true.)
    print '(a,6f12.6)', 'Two drops, MC / two-factor FD / SE: ',x%price,fd,x%standard_error
    if (any(x%status/=qf_ok) .or. any(abs(x%price-fd)>4*x%standard_error+.08_dp)) error stop 'Heston cash grid limit'

    ! The timing switch also works with stochastic variance and rates on the
    ! same held-out paths; at this model the call's exercise timing matters.
    m%rates%rate_vol=.035_dp
    m%stock_rate_correlation=.5_dp
    before_x=hybrid_hw_bermudan_strip(sides,100._dp,[90._dp,105._dp],m,two,18000,36000,64,615,jumps, &
        exercise_before_cash=.true.)
    after_x=hybrid_hw_bermudan_strip(sides,100._dp,[90._dp,105._dp],m,two,18000,36000,64,615,jumps, &
        exercise_before_cash=.false.)
    if (any(before_x%status/=qf_ok) .or. any(after_x%status/=qf_ok)) error stop 'three-factor two-drop timing'
    if (any(before_x%european/=after_x%european) .or. before_x(1)%price<=after_x(1)%price+.2_dp) &
        error stop 'three-factor event timing or path sharing'
    print '(a,4f12.6)', 'Full model before/after (call then put): ',before_x(1)%price,after_x(1)%price, &
        before_x(2)%price,after_x(2)%price
end program test_hybrid_hw_cash
