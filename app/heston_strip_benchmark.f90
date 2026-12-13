program heston_strip_benchmark
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_result,heston_price,heston_price_strip
    implicit none
    integer, parameter :: n=64,repeats=3
    real(dp), parameter :: times(3) = [7.0_dp/365,0.5_dp,2.0_dp]
    type(heston_parameters), parameter :: p = heston_parameters(0.032_dp,1.4_dp,0.045_dp,0.55_dp,-0.72_dp)
    type(heston_result) :: scalar(n),batch(n)
    real(dp) :: strike(n),t,t0,t1,single_seconds,strip_seconds
    integer :: side(n),i,j,rep,nf
    integer(int64) :: ne
    do i=1,n
        strike(i) = 70+65.0_dp*(i-1)/(n-1)
        side(i) = merge(qf_call,qf_put,mod(i,2) == 1)
    end do
    print '(a)', 'maturity,contracts,max_price_difference,scalar_cf,strip_cf,fallbacks,speedup'
    do j=1,size(times)
        t = times(j)
        single_seconds = huge(1.0_dp)
        strip_seconds = huge(1.0_dp)
        do rep=1,repeats
            call cpu_time(t0)
            scalar = heston_price(side,100.0_dp,strike,t,0.03_dp,0.012_dp,p)
            call cpu_time(t1)
            single_seconds = min(single_seconds,t1-t0)
            call cpu_time(t0)
            call heston_price_strip(side,100.0_dp,strike,t,0.03_dp,0.012_dp,p,batch,ne,nf)
            call cpu_time(t1)
            strip_seconds = min(strip_seconds,t1-t0)
        end do
        if (any(batch%status /= qf_ok) .or. any(scalar%status /= qf_ok)) error stop 'Benchmark pricing failed'
        print '(f10.6,a,i0,a,es12.4,3(a,i0),a,f10.3)', t,',',n,',',maxval(abs(batch%price-scalar%price)), &
              ',',sum(scalar%evaluations),',',ne,',',nf,',',single_seconds/max(strip_seconds,tiny(1.0_dp))
    end do
end program heston_strip_benchmark
