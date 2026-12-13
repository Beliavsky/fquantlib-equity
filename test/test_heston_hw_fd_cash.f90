program test_heston_hw_fd_cash
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    use qf_cash
    use qf_exercise
    implicit none
    type(heston_parameters) :: m
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: a,b,p(2),r1,r2
    type(cash_dividends) :: cash,no_cash
    type(exercise_schedule) :: date
    real(dp) :: u(3,2,3),stock(3),z(3),want,t,maxerr,identity_error
    real(dp), parameter :: ref(2,2)=reshape([9.709431431744761_dp,16.812935280080392_dp, &
                                           7.028506416045040_dp,17.635878331390460_dp],[2,2])
    real(dp), parameter :: k(2)=[95._dp,105._dp]
    integer, parameter :: side(2)=[qf_call,qf_put]
    integer :: i,j,l,st
    stock=[10._dp,30._dp,60._dp]
    do l=1,3
        z(l)=1000._dp*(l-1)
        do j=1,2
            u(:,j,l)=stock+100*(j-1)+z(l)
        end do
    end do
    call remap_hw_cash_grid(stock,5._dp,z,u,st)
    if (st/=qf_ok.or.u(2,2,3)/=2125) error stop 'tensor remap missed an interior variance/rate line'
    do l=1,3
        do j=1,2
            if (u(3,j,l)/=55+100*(j-1)+z(l)) error stop 'wrong line in cash interpolation'
        end do
        if (u(1,1,l)/=z(l)+5) error stop 'interpolate from absorbing zero'
    end do
    call remap_hw_cash_grid(stock,99._dp,z,u,st)
    do l=1,3
        if (any(u(:,:,l)/=z(l))) error stop 'cash floor depends only on rate'
    end do
    call make_cash_dividends([.25_dp,.25_dp],[2._dp,3._dp],cash,st)
    if (st/=qf_invalid) error stop 'duplicate event must be combined by caller'

    m=heston_parameters(.05_dp,1.1_dp,.045_dp,.38_dp,-.55_dp)
    hw=heston_hw_rate_parameters(.09_dp,.018_dp)
    t=1
    call make_cash_dividends([t],[5._dp],cash,st)
    a=heston_hw_fd_price(qf_call,100._dp,100._dp,t,.035_dp,.018_dp,m,hw,.3_dp,dividends=cash)
    b=heston_hw_fd_price(qf_call,100._dp,105._dp,t,.035_dp,.018_dp,m,hw,.3_dp)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.a%cash_events/=1) error stop 'expiry call status'
    identity_error=abs(a%price-b%price)
    ! Resolve both strikes in the exact identity P(K+D)-P(D).
    call make_cash_dividends([t],[60._dp],cash,st)
    a=heston_hw_fd_price(qf_put,100._dp,100._dp,t,.035_dp,.018_dp,m,hw,.3_dp,dividends=cash)
    call heston_hw_fd_price_strip(qf_put,100._dp,[160._dp,60._dp],t,.035_dp,.018_dp,m,hw,.3_dp,p)
    if (a%status/=qf_ok.or.any(p%status/=qf_ok)) error stop 'expiry put status'
    identity_error=max(identity_error,abs(a%price-(p(1)%price-p(2)%price)))
    if (identity_error>.012_dp) error stop 'terminal shifted strike'
    call make_cash_dividends([t],[5._dp],cash,st)
    a=heston_hw_fd_price(qf_call,100._dp,100._dp,t,.035_dp,.018_dp,m,hw,.3_dp,dividends=cash,expiry_before_cash=.true.)
    b=heston_hw_fd_price(qf_call,100._dp,100._dp,t,.035_dp,.018_dp,m,hw,.3_dp)
    if (a%status/=qf_ok.or.a%price/=b%price.or.a%cash_events/=0) error stop 'expiry-before ignores terminal cash'

    t=1.25_dp
    call make_cash_dividends([.5_dp],[12._dp],cash,st)
    call make_cash_dividends([.5_dp],[0._dp],no_cash,st)
    call make_exercise_schedule([.5_dp],date,st)
    m=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.3_dp)
    hw=heston_hw_rate_parameters(.15_dp,.025_dp)
    maxerr=0
    do i=1,2
        a=heston_hw_fd_price(side(i),100._dp,k(i),t,.04_dp,.01_dp,m,hw,.35_dp, &
                             129,33,23,100,exercise=date,dividends=cash,exercise_before_cash=.true.)
        b=heston_hw_fd_price(side(i),100._dp,k(i),t,.04_dp,.01_dp,m,hw,.35_dp, &
                             129,33,23,100,exercise=date,dividends=cash)
        if (a%status/=qf_ok.or.b%status/=qf_ok.or.a%exercise_steps/=1.or.b%cash_events/=1) error stop 'Bermudan event'
        maxerr=max(maxerr,abs(a%price-ref(i,1)),abs(b%price-ref(i,2)))
    end do
    if (maxerr>.018_dp) error stop 'independent Gaussian event quadrature'
    a=heston_hw_fd_price(qf_call,100._dp,k(1),t,.04_dp,.01_dp,m,hw,.35_dp, &
                         113,29,21,128,american=.true.,dividends=cash,exercise_before_cash=.true.)
    b=heston_hw_fd_price(qf_call,100._dp,k(1),t,.04_dp,.01_dp,m,hw,.35_dp, &
                         113,29,21,128,american=.true.,dividends=cash)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.min(a%price,b%price)<ref(1,1)-.1_dp.or. &
        a%exercise_steps/=129.or.b%cash_events/=1) error stop 'American cash rollback'
    call heston_hw_fd_price_strip(qf_call,100._dp,k,t,.04_dp,.01_dp,m,hw,.35_dp,p, &
                                   81,21,15,64,dividends=cash)
    r1=heston_hw_fd_price(qf_call,200._dp,2*k(1),t,.04_dp,.01_dp,m,hw,.35_dp,81,21,15,64,dividends=double())
    if (any(p%status/=qf_ok).or.r1%status/=qf_ok.or.abs(r1%price-2*p(1)%price)>1.e-11_dp) error stop 'cash scale'
    if (p(1)%price<=p(2)%price) error stop 'cash strip strike monotonicity'
    r1=heston_hw_fd_price(qf_call,100._dp,k(1),t,.04_dp,.01_dp,m,hw,.35_dp,81,21,15,64,dividends=no_cash)
    r2=heston_hw_fd_price(qf_call,100._dp,k(1),t,.04_dp,.01_dp,m,hw,.35_dp,81,21,15,64)
    if (r1%status/=qf_ok.or.r1%price/=r2%price) error stop 'zero cash unchanged'
    call make_cash_dividends([.25_dp],[1.e6_dp],cash,st)
    call make_exercise_schedule([.5_dp],date,st)
    hw%rate_vol=0
    t=1
    do i=1,2
        want=100*exp(-.04_dp*.5_dp)
        if (i==2) want=100*exp(.04_dp)
        a=heston_hw_fd_price(qf_put,100._dp,100._dp,t,merge(.04_dp,-.04_dp,i==1),0._dp,m,hw,0._dp, &
                             65,17,9,80,exercise=date,dividends=cash)
        if (a%status/=qf_ok.or.abs(a%price-want)>.001_dp) error stop 'zero-stock stopping under signed rates'
    end do
    hw%rate_vol=.025_dp
    a=heston_hw_fd_price(qf_put,100._dp,100._dp,t,.04_dp,0._dp,m,hw,.35_dp,81,21,19,80,dividends=cash)
    if (a%status/=qf_ok.or.abs(a%price-100*exp(-.04_dp))>.002_dp) error stop 'zero-stock stochastic-rate bond'
    print '(a,f10.6,a,f10.6)', 'Cash quadrature gap ',maxerr,'; expiry identity gap ',identity_error
contains
    pure function double() result(c)
        type(cash_dividends) :: c
        integer :: st
        call make_cash_dividends([.5_dp],[24._dp],c,st)
    end function
end program
