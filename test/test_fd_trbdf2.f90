program test_fd_trbdf2
    use qf_equity, only: dp,qf_ok,qf_invalid,bsm_result,bsm_price_greeks
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_fd, only: fd_result
    use qf_fd_strip, only: finite_difference_strip,fd_damped_cn,fd_trbdf2
    implicit none
    integer, parameter :: sides(4)=[1,-1,1,-1]
    real(dp), parameter :: k(4)=[97._dp,97._dp,103._dp,103._dp],s=100._dp,t=30._dp/365
    real(dp), parameter :: r=.045_dp,q=.012_dp,vol=.28_dp
    type(fd_result) :: cn(4),v(4),w(4),e(4)
    type(bsm_result) :: exact(4)
    type(cash_dividends) :: cash,zero
    integer :: rc
    cn=finite_difference_strip(sides,s,k,t,r,q,vol,320,96,american=.false.)
    v=finite_difference_strip(sides,s,k,t,r,q,vol,320,96,american=.false.,time_scheme=fd_damped_cn)
    if (any(cn%price/=v%price) .or. any(cn%gamma/=v%gamma)) error stop 'explicit CN default'
    exact=bsm_price_greeks(sides,s,k,t,r,q,vol)
    v=finite_difference_strip(sides,s,k,t,r,q,vol,384,160,american=.false.,time_scheme=fd_trbdf2)
    if (any(v%status/=qf_ok) .or. maxval(abs(v%price-exact%price))>9.e-4_dp) error stop 'European analytic price'
    if (maxval(abs(v%gamma-exact%gamma))>7.e-5_dp) error stop 'European analytic gamma'
    if (any(v%extra_implicit)) error stop 'adaptive theta is CN-only'
    call make_cash_dividends([5._dp/365,17._dp/365],[2._dp,1._dp],cash,rc)
    if (rc/=qf_ok) error stop 'cash schedule'
    v=finite_difference_strip(sides,s,k,t,r,q,vol,384,700,dividends=cash,time_scheme=fd_trbdf2)
    w=finite_difference_strip(sides,s,k,t,r,q,vol,384,2200,dividends=cash)
    e=finite_difference_strip(sides,s,k,t,r,q,vol,384,700,american=.false.,dividends=cash,time_scheme=fd_trbdf2)
    if (any(v%status/=qf_ok) .or. any(w%status/=qf_ok) .or. any(e%status/=qf_ok)) error stop 'cash price'
    if (maxval(abs(v%price-w%price))>5.e-4_dp .or. maxval(abs(v%gamma-w%gamma))>5.e-5_dp) error stop 'cash refinement'
    if (minval(v%price-e%price)< -2.e-8_dp) error stop 'American exercise'
    if (minval(v%price-max(0._dp,sides*(s-k)))< -1.e-13_dp) error stop 'obstacle'
    call make_cash_dividends([5._dp/365],[0._dp],zero,rc)
    v=finite_difference_strip(sides,s,k,t,r,q,vol,384,48,time_scheme=fd_trbdf2,dividends=zero)
    w=finite_difference_strip(sides,s,k,t,r,q,[(vol,rc=1,4)],384,48,time_scheme=fd_trbdf2)
    if (any(v%price/=w%price)) error stop 'zero cash is not an event'
    v=finite_difference_strip(sides,s,k,t,r,q,vol,384,48,time_scheme=-1)
    if (any(v%status/=qf_invalid)) error stop 'invalid method'
    print *, 'TR-BDF2: European price and gamma, American cash refinement, unchanged default, and schedule limits passed.'
end program
