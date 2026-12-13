program cev_cash_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_cev_fd, only: cev_grid_result,cev_spot_fd_strip
    use qf_cash, only: cash_dividends,make_cash_dividends
    implicit none
    integer, parameter :: side(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp), parameter :: k(6)=[85._dp,100._dp,115._dp,85._dp,100._dp,115._dp], &
        s=100._dp,t=.75_dp,d=.375_dp,alpha=1.8_dp,beta=.5_dp,r=.05_dp,q=.01_dp
    type(cash_dividends) :: cash
    type(cev_grid_result) :: eu(6),pre(6),post(6),am(6)
    integer :: i,stat
    call make_cash_dividends([d],[12._dp],cash,stat)
    if (stat/=qf_ok) error stop 'bad cash schedule'
    eu=cev_spot_fd_strip(side,s,k,t,alpha,beta,r,q,1000,1500,dividends=cash)
    pre=cev_spot_fd_strip(side,s,k,t,alpha,beta,r,q,1000,1500,dividends=cash,exercise_times=[d])
    post=cev_spot_fd_strip(side,s,k,t,alpha,beta,r,q,1000,1500,dividends=cash, &
        exercise_times=[d],exercise_before_cash=.false.)
    am=cev_spot_fd_strip(side,s,k,t,alpha,beta,r,q,1000,1500,dividends=cash,american=.true.)
    if (any(eu%status/=qf_ok) .or. any(pre%status/=qf_ok) .or. &
        any(post%status/=qf_ok) .or. any(am%status/=qf_ok)) error stop 'CEV cash grid failed'
    print '(a)',' Right     Strike      European    Before drop     After drop      American'
    do i=1,size(k)
        print '(a6,f11.2,4f15.6)',merge('Call','Put ',side(i)==qf_call),k(i), &
            eu(i)%price,pre(i)%price,post(i)%price,am(i)%price
    end do
end program
