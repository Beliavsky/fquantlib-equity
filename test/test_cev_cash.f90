program test_cev_cash
    use, intrinsic :: iso_fortran_env, only: iostat_end, int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cev, only: cev_result,cev_spot_european
    use qf_cev_fd, only: cev_grid_result,cev_spot_fd_strip
    use qf_cash, only: cash_dividends,make_cash_dividends
    implicit none
    type(cash_dividends) :: div,div2,zero
    type(cev_grid_result) :: v(1),pre(2),post(2),plain(2),none(2),a(2)
    type(cev_result) :: ref(2),floor_put
    integer, parameter :: sides(2)=[qf_call,qf_put]
    real(dp), parameter :: strikes(2)=[100._dp,100._dp]
    real(dp) :: s,alpha,r,q,t,d,j,k,value,err,worst(2),expected
    integer :: st,unit,ios,n,side,case_id,style,i
    character(160) :: header
    worst=0
    n=0
    open(newunit=unit,file='fixtures/cev_cash_quadrature.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) case_id,side,k,style,value
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'bad quadrature fixture'
        select case(case_id)
        case(1)
            s=100; alpha=1.8_dp; r=.05_dp; q=.01_dp; t=.75_dp; d=.375_dp; j=12
        case(2)
            s=.07_dp; alpha=.4_dp; r=.15_dp; q=0; t=2; d=.5_dp; j=.035_dp
        case default
            error stop 'bad fixture identifier'
        end select
        call make_cash_dividends([d],[j],div,st)
        if (st/=qf_ok) error stop 'cash fixture creation'
        select case(style)
        case(0)
            v=cev_spot_fd_strip([side],s,[k],t,alpha,.5_dp,r,q,1100,1700,dividends=div)
        case(1)
            v=cev_spot_fd_strip([side],s,[k],t,alpha,.5_dp,r,q,1100,1700,dividends=div,exercise_times=[d])
        case(2)
            v=cev_spot_fd_strip([side],s,[k],t,alpha,.5_dp,r,q,1100,1700,dividends=div, &
                exercise_times=[d],exercise_before_cash=.false.)
        case(3)
            call make_cash_dividends([d,.8_dp*t],[j,j/2],div2,st)
            if (st/=qf_ok) error stop 'two cash fixture creation'
            v=cev_spot_fd_strip([side],s,[k],t,alpha,.5_dp,r,q,1100,1700,dividends=div2)
        case default
            error stop 'bad exercise case'
        end select
        if (v(1)%status/=qf_ok) error stop 'cash fixture failed to price'
        err=abs(v(1)%price-value)
        worst(case_id)=max(worst(case_id),err)
        if (err>merge(.00015_dp,1.e-6_dp,case_id==1)) then
            print *,case_id,side,k,style,value,v(1)%price,err
            error stop 'cash quadrature comparison'
        end if
        n=n+1
    end do
    close(unit)
    if (n/=48) error stop 'incomplete cash reference fixture'
    print '(a,2es12.4)', 'Independent CEV cash-event quadrature: max differences ',worst

    s=100; alpha=1.8_dp; r=.05_dp; q=.01_dp; t=.75_dp
    call make_cash_dividends([t],[12._dp],div,st)
    plain=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200)
    pre=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200,dividends=div,expiry_before_cash=.true.)
    if (any(pre%status/=qf_ok)) error stop 'ineffective cash schedule rejected'
    do i=1,2
        if (transfer(plain(i)%price,0_int64)/=transfer(pre(i)%price,0_int64)) error stop 'ignored expiry dividend'
    end do
    post=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200,dividends=div,expiry_before_cash=.false.)
    if (any(post%status/=qf_ok)) error stop 'post cash at maturity'
    ref=cev_spot_european(sides,s,strikes+12,t,alpha,.5_dp,r,q)
    floor_put=cev_spot_european(qf_put,s,12._dp,t,alpha,.5_dp,r,q)
    ref(2)%price=ref(2)%price-floor_put%price
    if (maxval(abs(post%price-ref%price))>.001_dp) error stop 'cash-at-maturity shifted-strike identities'
    none=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200,dividends=div)
    if (any(none%status/=qf_invalid)) error stop 'ambiguous cash settlement accepted'
    call make_cash_dividends([.375_dp,t],[0._dp,0._dp],zero,st)
    none=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200,dividends=zero)
    if (any(none%status/=qf_ok)) error stop 'ineffective cash schedule rejected'
    do i=1,2
        if (transfer(plain(i)%price,0_int64)/=transfer(none(i)%price,0_int64)) error stop 'zero cash altered results'
    end do

    call make_cash_dividends([.25_dp,.5_dp],[25._dp,40._dp],div2,st)
    pre=cev_spot_fd_strip(sides,s,strikes-10,t,0._dp,.5_dp,r,0._dp,100,100,dividends=div2,exercise_times=[.25_dp])
    post=cev_spot_fd_strip(sides,s,strikes-10,t,0._dp,.5_dp,r,0._dp,100,100,dividends=div2, &
        exercise_times=[.25_dp],exercise_before_cash=.false.)
    expected=s-90*exp(-r*.25_dp)
    if (abs(pre(1)%price-expected)>1.e-12_dp .or. abs(post(1)%price)>1.e-12_dp) error stop 'deterministic pre/post call'
    a=cev_spot_fd_strip(sides,s,strikes-10,t,0._dp,.5_dp,r,0._dp,100,100,dividends=div2,american=.true.)
    if (abs(a(1)%price-expected)>1.e-12_dp .or. a(2)%price<post(2)%price) error stop 'deterministic American'

    call make_cash_dividends([.375_dp],[12._dp],div,st)
    pre=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200,dividends=div,exercise_times=[.375_dp])
    post=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200,dividends=div, &
        exercise_times=[.375_dp],exercise_before_cash=.false.)
    a=cev_spot_fd_strip(sides,s,strikes,t,alpha,.5_dp,r,q,1000,1200,dividends=div,american=.true.)
    if (any(a%status/=qf_ok) .or. any(a%price<max(pre%price,post%price)-1.e-6_dp)) error stop 'American schedule bounds'
    if (pre(1)%price<=post(1)%price+.5_dp .or. post(2)%price<=pre(2)%price) error stop 'exercise ordering effect'
    print '(a,2f12.6)', 'ATM call: exercise before versus after drop ',pre(1)%price,post(1)%price
end program
