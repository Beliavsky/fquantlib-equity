program rough_heston_lifted_demo
    use qf_equity, only: dp,qf_call,qf_ok
    use qf_heston, only: heston_parameters
    use qf_rough_heston
    implicit none
    type(rough_heston_parameters) :: m
    type(rough_heston_result) :: strip(3),adams(3)
    type(rough_heston_diagnostics) :: diag
    integer, parameter :: sides(3)=[qf_call,qf_call,qf_call],factors(4)=[8,20,40,80]
    real(dp), parameter :: k(3)=[97._dp,100._dp,103._dp],t=30/365._dp
    real(dp) :: t0,t1
    integer :: i
    m=rough_heston_parameters(heston_parameters(.04_dp,.3_dp,.04_dp,.4_dp,-.7_dp),.1_dp)
    call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,adams,diag,1024)
    if (any(adams%status/=qf_ok)) error stop 'Adams reference failed'
    print '(a)', '30-day calls, strikes 97, 100, 103'
    print '(a,3f13.7)', 'Adams:          ',adams%price
    print '(a)', 'Factors              Prices     (three strikes)      Max gap       CPU ms'
    do i=1,size(factors)
        call cpu_time(t0)
        call rough_heston_price_strip(sides,100._dp,k,t,.03_dp,.01_dp,m,strip,diag, &
                                      method=rough_heston_lifted,factors=factors(i),adams_fallback=.false.)
        call cpu_time(t1)
        if (any(strip%status/=qf_ok)) error stop 'Lifted strip failed'
        print '(i7,5f13.7)', factors(i),strip%price,maxval(abs(strip%price-adams%price)),1000*(t1-t0)
    end do
end program
