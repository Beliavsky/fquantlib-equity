program test_heston_slv
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, black_price
    use qf_heston, only: heston_parameters
    use qf_heston_fd, only: heston_fd_price,heston_fd_result,heston_fd_price_strip,heston_slv_fd_price, &
                            heston_slv_fd_price_strip
    use qf_heston_leverage, only: heston_leverage_surface,make_heston_leverage,valid_heston_leverage,heston_leverage_value
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(heston_parameters) :: p,scaled
    type(heston_leverage_surface) :: lev,bad
    type(heston_fd_result) :: a,b,strip(3),baseline(3), reverse(3)
    type(exercise_schedule) :: schedule
    integer :: st
    real(dp) :: ref
    real(dp), parameter :: k(3)=[85._dp,100._dp,115._dp]
    p=heston_parameters(.04_dp,1.5_dp,.045_dp,.45_dp,-.65_dp)
    call make_exercise_schedule([.25_dp,.75_dp],schedule,st)
    if (st/=qf_ok) error stop 'setup schedule'
    lev=make_heston_leverage([0._dp],[100._dp],reshape([1._dp],[1,1]))
    a=heston_slv_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.025_dp,p,lev,exercise=schedule)
    b=heston_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.025_dp,p,exercise=schedule)
    if (a%status/=qf_ok.or.abs(a%price-b%price)>1.e-13_dp) error stop 'SLV unit coefficient'
    call heston_slv_fd_price_strip(qf_put,100._dp,k,1._dp,.04_dp,.025_dp,p,lev,strip,exercise=schedule)
    call heston_fd_price_strip(qf_put,100._dp,k,1._dp,.04_dp,.025_dp,p,baseline,exercise=schedule)
    if (any(strip%status/=qf_ok).or.any(abs(strip%price-baseline%price)>1.e-13_dp)) error stop 'unit strip equality'

    ! A constant L multiplies variance by L²; the Heston vol of vol then scales by L.
    lev=make_heston_leverage([0._dp],[100._dp],reshape([1.2_dp],[1,1]))
    scaled=p
    scaled%v0=p%v0*1.2_dp**2
    scaled%theta=p%theta*1.2_dp**2
    scaled%sigma=p%sigma*1.2_dp
    a=heston_slv_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,.025_dp,p,lev,384,144,360)
    b=heston_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,.025_dp,scaled,spot_steps=384,variance_steps=144,time_steps=360)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.abs(a%price-b%price)>.002_dp) error stop 'constant leverage scaling'

    p=heston_parameters(.04_dp,1.5_dp,.04_dp,0._dp,-.65_dp)
    lev=make_heston_leverage([0._dp,1._dp],[100._dp],reshape([.8_dp,1.2_dp],[2,1]))
    a=heston_slv_fd_price(qf_call,100._dp,100._dp,1._dp,.04_dp,.025_dp,p,lev,384,128,360)
    ref=black_price(qf_call,100*exp(.015_dp),100._dp,exp(-.04_dp),sqrt(.04_dp*(.8_dp**2+.8_dp*1.2_dp+1.2_dp**2)/3))
    if (a%status/=qf_ok.or.abs(a%price-ref)>.002_dp) error stop 'time-only deterministic Black limit'

    p=heston_parameters(.04_dp,1.5_dp,.045_dp,.45_dp,-.65_dp)
    lev=make_heston_leverage([0._dp,1._dp],[85._dp,115._dp],reshape([1.30_dp,1.18_dp,.85_dp,.99_dp],[2,2]))
    if (abs(heston_leverage_value(lev,.5_dp,100._dp)-1.08_dp)>1.e-14_dp) error stop 'bilinear interpolation'
    if (abs(heston_leverage_value(lev,-1._dp,30._dp)-1.30_dp)>1.e-14_dp) error stop 'constant extrapolation'
    call heston_slv_fd_price_strip(qf_put,100._dp,k,1._dp,.04_dp,.025_dp,p,lev,strip,128,48,96,exercise=schedule)
    call heston_slv_fd_price_strip(qf_put,100._dp,k(3:1:-1),1._dp,.04_dp,.025_dp,p,lev,reverse,128,48,96,exercise=schedule)
    if (any(strip%status/=qf_ok)) error stop 'nonflat strip status'
    if (any(abs(strip%price-reverse(3:1:-1)%price)>1.e-13_dp)) error stop 'strike order'
    a=heston_slv_fd_price(qf_put,100._dp,100._dp,1._dp,.04_dp,.025_dp,p,bad)
    if (a%status/=qf_invalid) error stop 'bad surface not rejected'
    bad=make_heston_leverage([1._dp,0._dp],[100._dp],reshape([.8_dp,1.2_dp],[2,1]))
    if (valid_heston_leverage(bad)) error stop 'unsorted knots'
end program test_heston_slv
