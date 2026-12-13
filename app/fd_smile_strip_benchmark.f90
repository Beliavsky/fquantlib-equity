program fd_smile_strip_benchmark
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,make_cash_dividends
    use qf_fd_strip, only: finite_difference_strip
    implicit none
    integer, parameter :: n=64,nx=384,nt=576,repeats=4
    real(dp), parameter :: s=100._dp,t=.5_dp,r=.05_dp,q=0._dp
    real(dp), parameter :: vols(4)=[.18_dp,.23_dp,.28_dp,.33_dp]
    character(16), parameter :: labels(3)=[character(16)::'common','four_repeated','all_distinct']
    type(fd_result) :: single(n),batch(n)
    type(cash_dividends) :: div
    integer :: i,j,m,side(n),rc
    real(dp) :: k(n),vol(n),start,elapsed(2),chk(2),err
    call make_cash_dividends([.04_dp,.32_dp],[3.5_dp,2._dp],div,rc)
    if (rc/=qf_ok) error stop 'invalid benchmark dividend schedule'
    do i=1,n/2
        side(2*i-1:2*i)=[qf_call,qf_put]
        k(2*i-1:2*i)=80+40._dp*(i-1)/(n/2-1)
    end do
    print '(a)', 'volatility_case,contracts,scalar_ms_per_price,batch_ms_per_price,speedup,max_price_difference'
    do m=1,3
        select case(m)
        case(1)
            vol=.25_dp
        case(2)
            vol=[(vols(mod(i-1,size(vols))+1),i=1,n)]
        case(3)
            vol=[(.18_dp+.15_dp*(i-1)/(n-1),i=1,n)]
        end select
        single=finite_difference_price(side,s,k,t,r,q,vol,nx,nt,dividends=div,concentrated=.true.)
        batch=finite_difference_strip(side,s,k,t,r,q,vol,nx,nt,dividends=div)
        if (any(single%status/=qf_ok) .or. any(batch%status/=qf_ok)) error stop 'benchmark solve failed'
        err=maxval(abs(single%price-batch%price))
        if (err>.005_dp) error stop 'mesh disagreement larger than expected'
        chk=0
        call cpu_time(start)
        do j=1,repeats
            single=finite_difference_price(side,s,k,t,r,q,vol,nx,nt,dividends=div,concentrated=.true.)
            chk(1)=chk(1)+sum(single%price)
        end do
        call cpu_time(elapsed(1))
        elapsed(1)=elapsed(1)-start
        call cpu_time(start)
        do j=1,repeats
            batch=finite_difference_strip(side,s,k,t,r,q,vol,nx,nt,dividends=div)
            chk(2)=chk(2)+sum(batch%price)
        end do
        call cpu_time(elapsed(2))
        elapsed(2)=elapsed(2)-start
        if (abs(chk(1)-chk(2))>n*repeats*.005_dp) error stop 'invalid price checksum'
        print '(a,",",i0,4(",",es14.6))',trim(labels(m)),n,elapsed*1.e3_dp/(n*repeats),elapsed(1)/elapsed(2),err
    end do
end program fd_smile_strip_benchmark
