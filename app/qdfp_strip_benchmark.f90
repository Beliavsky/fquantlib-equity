program qdfp_strip_benchmark
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_qdfp, only: qdfp_result,qdfp_price,qdfp_strip
    implicit none
    integer, parameter :: widths(3)=[16,64,256], markets=3
    real(dp), parameter :: maturities(markets)=[30/365._dp,1._dp,2._dp], rates(markets)=[.04_dp,.05_dp,.025_dp], &
        yields(markets)=[.09_dp,.05_dp,0._dp], vols(markets)=[.18_dp,.30_dp,.45_dp]
    integer :: i,j,m,w,n,reps
    integer, allocatable :: side(:)
    real(dp), allocatable :: k(:)
    type(qdfp_result), allocatable :: individual(:),batch(:)
    real(dp) :: start,elapsed(2),chk(2),err

    print '(a)', 'strikes_per_side,markets,scalar_us_per_price,batch_us_per_price,speedup,max_raw_difference'
    do w=1,size(widths)
        n=2*widths(w)
        reps=max(10,8000/(n*markets))
        allocate(side(n),k(n),individual(n),batch(n))
        do i=1,widths(w)
            k(2*i-1:2*i)=50+115._dp*(i-1)/(widths(w)-1)
            side(2*i-1:2*i)=[qf_call,qf_put]
        end do
        err=0
        chk=0
        do m=1,markets
            individual=qdfp_price(side,100._dp,k,maturities(m),rates(m),yields(m),vols(m))
            batch=qdfp_strip(side,100._dp,k,maturities(m),rates(m),yields(m),vols(m))
            if (any(individual%status/=qf_ok) .or. any(batch%status/=qf_ok)) error stop 'pricing failed'
            err=max(err,maxval(abs(individual%raw_price-batch%raw_price)))
        end do
        if (err>2.e-8_dp) error stop 'scalar/batch prices diverged'
        call cpu_time(start)
        do j=1,reps
            do m=1,markets
                individual=qdfp_price(side,100._dp,k,maturities(m),rates(m),yields(m),vols(m))
                chk(1)=chk(1)+sum(individual%price)
            end do
        end do
        call cpu_time(elapsed(1))
        elapsed(1)=elapsed(1)-start
        call cpu_time(start)
        do j=1,reps
            do m=1,markets
                batch=qdfp_strip(side,100._dp,k,maturities(m),rates(m),yields(m),vols(m))
                chk(2)=chk(2)+sum(batch%price)
            end do
        end do
        call cpu_time(elapsed(2))
        elapsed(2)=elapsed(2)-start
        if (abs(chk(1)-chk(2))>1.e-6_dp) error stop 'benchmark price checksum differs'
        print '(i0,",",i0,4(",",es14.6))', n/2,markets,elapsed*1.e6_dp/(n*reps*markets),elapsed(1)/elapsed(2),err
        deallocate(side,k,individual,batch)
    end do
end program
