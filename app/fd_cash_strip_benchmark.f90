program fd_cash_strip_benchmark
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,make_cash_dividends
    use qf_fd_strip, only: finite_difference_strip
    implicit none
    integer, parameter :: widths(2)=[8,32], markets=2, nx=384, nt=576, repeat_days=3
    real(dp), parameter :: t(markets)=[60/365._dp,180/365._dp], r(markets)=[.04_dp,.03_dp], &
        vol(markets)=[.20_dp,.18_dp]
    type(cash_dividends) :: div(markets)
    type(fd_result), allocatable :: scalar(:),batch(:)
    integer, allocatable :: side(:)
    real(dp), allocatable :: k(:)
    real(dp) :: start,time(2),worst,chk(2)
    integer :: n,j,m,sz,i,rc

    call make_cash_dividends([4/365._dp],[8._dp],div(1),rc)
    if (rc/=qf_ok) error stop 'bad dividend schedule'
    call make_cash_dividends([15/365._dp,130/365._dp],[3.5_dp,2._dp],div(2),rc)
    if (rc/=qf_ok) error stop 'bad dividend schedule'
    print '(a)', 'strikes_per_side,markets,scalar_ms_per_price,batch_ms_per_price,speedup,max_price_difference'
    do sz=1,size(widths)
        n=2*widths(sz)
        allocate(side(n),k(n),scalar(n),batch(n))
        do i=1,widths(sz)
            side(2*i-1:2*i)=[qf_call,qf_put]
            k(2*i-1:2*i)=80+40._dp*(i-1)/(widths(sz)-1)
        end do
        worst=0
        do m=1,markets
            scalar=finite_difference_price(side,100._dp,k,t(m),r(m),0._dp,vol(m),nx,nt,dividends=div(m),concentrated=.true.)
            batch=finite_difference_strip(side,100._dp,k,t(m),r(m),0._dp,vol(m),nx,nt,dividends=div(m))
            if (any(scalar%status/=qf_ok) .or. any(batch%status/=qf_ok)) error stop 'benchmark solve failed'
            worst=max(worst,maxval(abs(batch%price-scalar%price)))
        end do
        chk=0
        call cpu_time(start)
        do j=1,repeat_days
            do m=1,markets
                scalar=finite_difference_price(side,100._dp,k,t(m),r(m),0._dp,vol(m),nx,nt, &
                    dividends=div(m),concentrated=.true.)
                chk(1)=chk(1)+sum(scalar%price)
            end do
        end do
        call cpu_time(time(1))
        time(1)=time(1)-start
        call cpu_time(start)
        do j=1,repeat_days
            do m=1,markets
                batch=finite_difference_strip(side,100._dp,k,t(m),r(m),0._dp,vol(m),nx,nt,dividends=div(m))
                chk(2)=chk(2)+sum(batch%price)
            end do
        end do
        call cpu_time(time(2))
        time(2)=time(2)-start
        if (abs(chk(1)-chk(2))>n*markets*repeat_days*.02_dp) error stop 'batch price benchmark disagrees'
        print '(i0,",",i0,4(",",es14.6))', n/2,markets,time*1.e3_dp/(n*markets*repeat_days),time(1)/time(2),worst
        deallocate(side,k,scalar,batch)
    end do
end program
