module sqrt_clv_test_smile
    use qf_equity, only: dp
    implicit none
contains
    pure real(dp) function vol(t,k) result(v)
        real(dp), intent(in) :: t,k
        v=.25_dp
    end function vol
end module sqrt_clv_test_smile

program test_sqrt_clv
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_sqrt_clv
    use sqrt_clv_test_smile
    implicit none
    type(sqrt_clv_kernel) :: kernel
    type(sqrt_clv_model) :: m
    type(sqrt_clv_slice) :: a,b,c
    type(sqrt_clv_diagnostic) :: d
    type(sqrt_clv_quote) :: cp,pp
    real(dp), allocatable :: x(:),p(:)
    integer :: st
    ! Central chi square with df=2 has exact two-node Laguerre roots times two.
    kernel=sqrt_clv_kernel(1._dp,.03125_dp,.25_dp,0._dp)
    call sqrt_clv_nodes(kernel,1._dp,2,x,p,st)
    if (st/=qf_ok.or.maxval(abs(x-2*[2-sqrt(2._dp),2+sqrt(2._dp)]))>1.e-12_dp) error stop 'Laguerre nodes'
    call sqrt_clv_nodes(kernel,1._dp,5,x,p,st,pmin=.35_dp,pmax=.9_dp)
    if (st/=qf_ok.or.abs(p(1)-.35_dp)>1.e-12_dp.or.abs(p(5)-.9_dp)>1.e-12_dp) error stop 'clipped endpoints'
    kernel=sqrt_clv_kernel(1._dp,.04_dp,.25_dp,.04_dp)
    call fit_sqrt_clv(kernel,[.5_dp,1._dp],[100._dp,100._dp],[1._dp,1._dp],[1000._dp,1000._dp],7,vol,m,st)
    if (st/=qf_ok) error stop 'fit'
    call prepare_sqrt_clv(m,.5_dp,a,st)
    call prepare_sqrt_clv(m,1._dp,b,st)
    call prepare_sqrt_clv(m,.75_dp,c,st)
    if (st/=qf_ok.or.abs(sqrt_clv_map(c,4._dp)-.5_dp*(sqrt_clv_map(a,4._dp)+sqrt_clv_map(b,4._dp)))>1.e-10_dp) &
        error stop 'interpolate values at the same raw state'
    cp=sqrt_clv_price(qf_call,b,109._dp,.97_dp)
    pp=sqrt_clv_price(qf_put,b,109._dp,.97_dp)
    d=sqrt_clv_check(b,100._dp)
    if (cp%status/=qf_ok.or.pp%status/=qf_ok.or.d%status/=qf_ok) error stop 'law evaluation'
    if (abs(cp%price-pp%price-.97_dp*(d%implied_forward-109))>1.e-9_dp) error stop 'mapped forward parity'
    if (max(cp%tail_bound,pp%tail_bound)>1.e-8_dp) error stop 'tail bound'
    call prepare_sqrt_clv(m,1.1_dp,c,st)
    if (st/=qf_invalid) error stop 'no extrapolation'
    print '(a)','Square-root CLV: analytic nodes, probability clipping, time interpolation and mapped-forward parity passed.'
end program test_sqrt_clv
