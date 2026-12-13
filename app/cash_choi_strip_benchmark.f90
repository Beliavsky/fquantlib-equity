program cash_choi_strip_benchmark
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_fd, only: fd_result
    use qf_fd_strip, only: finite_difference_strip
    use qf_cash_choi
    implicit none
    integer,parameter :: n=42,rep=40,nx=620,nt=660
    real(dp),parameter :: s=100._dp,t=548._dp/365,r=.035_dp,q=.012_dp,vol=.24_dp
    real(dp),parameter :: dt(4)=[91._dp,183._dp,274._dp,365._dp]/365,cash(4)=[3._dp,4._dp,3._dp,5._dp]
    type(cash_dividends) :: fd
    type(choi_cash_schedule) :: ch
    type(fd_result) :: a(n),coarse(n)
    type(choi_cash_result) :: b(n)
    real(dp) :: k(n),start,tf,tc,checks(2)
    integer :: side(n),i,j,st
    do i=1,n/2
        k(2*i-1:2*i)=56+4*i
        side(2*i-1:2*i)=[qf_put,qf_call]
    end do
    call make_cash_dividends(dt,cash,fd,st)
    if (st/=qf_ok) error stop 'Invalid FD test schedule'
    ch=prepare_choi_cash(t,r,q,vol,dt,cash)
    a=finite_difference_strip(side,s,k,t,r,q,vol,nx,nt,american=.false.,dividends=fd)
    coarse=finite_difference_strip(side,s,k,t,r,q,vol,350,420,american=.false.,dividends=fd)
    b=cash_dividend_choi_price(ch,side,s,k)
    if (any(a%status/=qf_ok).or.any(b%status/=qf_ok).or.any(coarse%status/=qf_ok)) error stop 'Benchmark unavailable'
    print '(a)', 'prices,fd_vs_choi_max,fd_coarse_vs_fine_max,maximum_choi_nodes'
    print '(i0,2(a,es24.16e3),a,i0)',n,',',maxval(abs(a%price-b%price)),',',maxval(abs(a%price-coarse%price)),',',maxval(b%nodes)
    checks=0
    call cpu_time(start)
    do j=1,rep
        b=cash_dividend_choi_price(ch,side,s,k)
        checks(1)=checks(1)+sum(b%price)
    end do
    call cpu_time(tc)
    tc=(tc-start)/rep
    call cpu_time(start)
    do j=1,rep
        a=finite_difference_strip(side,s,k,t,r,q,vol,nx,nt,american=.false.,dividends=fd)
        checks(2)=checks(2)+sum(a%price)
    end do
    call cpu_time(tf)
    tf=(tf-start)/rep
    if (abs(checks(1)-checks(2))>rep*n*.02_dp) error stop 'Checksum mismatch'
    print '(a)','choi_ms,fd_strip_ms,speedup'
    print '(es24.16e3,2(a,es24.16e3))',1000*tc,',',1000*tf,',',tf/tc
end program
