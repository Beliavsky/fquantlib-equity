program test_fd_smile_strip
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_quiet_nan,ieee_value,ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,black_price
    use qf_fd, only: fd_result,fd_bad_grid,cash_dividends,make_cash_dividends,finite_difference_price
    use qf_fd_strip, only: finite_difference_strip
    implicit none
    integer, parameter :: n=5
    integer :: u,rc,i,calls(n)
    real(dp) :: k(n),vol(n),threshold(n),am(n),eu(n),continuation(n),nan,err_coarse,err_fine,err_eu,err_scalar
    type(cash_dividends) :: div,tiny_wait
    type(fd_result) :: a(n),b(n),e(n),separate(n),same_array(n),same_scalar(n),reverse(n),choice(2),invalid(4)
    type(fd_result) :: empty(0)

    open(newunit=u,file='fixtures/fd_smile_integrals.csv',status='old',action='read')
    read(u,*)
    do i=1,n
        read(u,*,iostat=rc) k(i),vol(i),threshold(i),am(i),eu(i),continuation(i)
        if (rc/=0) error stop 'bad integral fixture'
    end do
    read(u,*,iostat=rc)
    if (rc/=iostat_end) error stop 'fixture row count'
    close(u)
    calls=qf_call
    call make_cash_dividends([.25_dp],[5._dp],div,rc)
    if (rc/=qf_ok) error stop 'invalid cash event'
    a=finite_difference_strip(calls,100._dp,k,.5_dp,.05_dp,0._dp,vol,512,1024,dividends=div)
    b=finite_difference_strip(calls,100._dp,k,.5_dp,.05_dp,0._dp,vol,2048,4096,dividends=div)
    e=finite_difference_strip(calls,100._dp,k,.5_dp,.05_dp,0._dp,vol,2048,4096,american=.false.,dividends=div)
    separate=finite_difference_price(calls,100._dp,k,.5_dp,.05_dp,0._dp,vol,2048,4096,dividends=div,concentrated=.true.)
    if (any(a%status/=qf_ok) .or. any(b%status/=qf_ok) .or. any(e%status/=qf_ok) .or. any(separate%status/=qf_ok)) &
        error stop 'volatility strip solve failed'
    err_coarse=maxval(abs(a%price-am))
    err_fine=maxval(abs(b%price-am))
    err_eu=maxval(abs(e%price-eu))
    err_scalar=maxval(abs(b%price-separate%price))
    print '(a,4(1x,es13.5))','Smile strip: American quad coarse/fine, European quad fine, scalar FD fine:', &
        err_coarse,err_fine,err_eu,err_scalar
    if (err_fine>=err_coarse .or. max(err_fine,err_eu)>1.2e-3_dp .or. err_scalar>2.e-4_dp) &
        error stop 'integral or refinement mismatch'
    if (any(b%price<e%price-1.e-10_dp)) error stop 'American below European'
    reverse=finite_difference_strip(calls,100._dp,k(n:1:-1),.5_dp,.05_dp,0._dp,vol(n:1:-1),512,1024,dividends=div)
    if (any(a%price/=reverse(n:1:-1)%price)) error stop 'row order changed smile prices'
    same_array=finite_difference_strip(calls,100._dp,k,.5_dp,.05_dp,0._dp,[(.24_dp,i=1,n)],256,512,dividends=div)
    same_scalar=finite_difference_strip(calls,100._dp,k,.5_dp,.05_dp,0._dp,.24_dp,256,512,dividends=div)
    if (any(same_scalar%price/=same_array%price)) error stop 'constant batch path changed'

    ! These two calls are ITM just before the same cash jump at spot 103.
    ! Different volatilities reverse the strike ordering for exercise.
    if (threshold(2)<=103 .or. threshold(3)>=103) error stop 'reference boundary order wrong'
    if (continuation(2)<=13 .or. continuation(3)>=3) error stop 'reference payoff ordering wrong'
    call make_cash_dividends([1.e-6_dp],[5._dp],tiny_wait,rc)
    choice=finite_difference_strip(calls(:2),103._dp,k(2:3),.250001_dp,.05_dp,0._dp,vol(2:3),2048,4096, &
        dividends=tiny_wait)
    if (any(choice%status/=qf_ok)) error stop 'pre-cash call check failed'
    if (abs(choice(1)%price-continuation(2))>2.e-3_dp .or. abs(choice(2)%price-3)>2.e-4_dp) &
        error stop 'per-volatility pre-dividend exercise reversal was lost'

    ! Likewise a higher strike put may continue when its volatility differs.
    choice=finite_difference_strip([qf_put,qf_put],100._dp,[105._dp,110._dp],.5_dp,.05_dp,0._dp,[0._dp,.80_dp],1024,2048)
    if (any(choice%status/=qf_ok)) error stop 'mixed deterministic/stochastic puts failed'
    if (abs(choice(1)%price-5)>1.e-12_dp .or. .not. ieee_is_nan(choice(1)%delta)) error stop 'deterministic put'
    if (choice(2)%price<black_price(qf_put,100*exp(.025_dp),110._dp,exp(-.025_dp),.8_dp*sqrt(.5_dp))-.002_dp) &
        error stop 'high-volatility put below European lower bound'

    nan=ieee_value(0._dp,ieee_quiet_nan)
    invalid=finite_difference_strip([qf_call,qf_put,qf_call,qf_put],100._dp,[95._dp,95._dp,95._dp,95._dp], &
        .5_dp,.05_dp,0._dp,[.25_dp,-.01_dp,nan,80._dp],128,256,dividends=div)
    if (any(invalid%status/=[qf_ok,qf_invalid,qf_invalid,fd_bad_grid])) error stop 'bad volatility polluted strip'
    invalid=finite_difference_strip([qf_call,qf_put,qf_call,qf_put],100._dp,[95._dp,95._dp,95._dp,95._dp], &
        .5_dp,.05_dp,0._dp,[.25_dp,.25_dp],128,256,dividends=div)
    if (any(invalid%status/=qf_invalid)) error stop 'volatility shape mismatch'
    empty=finite_difference_strip([integer::],100._dp,[real(dp)::],.5_dp,.05_dp,0._dp,[real(dp)::],128,256,dividends=div)
    print '(a)', 'Smile strip: pre-cash calls and puts both preserve unequal-volatility exercise reversals.'
end program test_fd_smile_strip
