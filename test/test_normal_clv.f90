module normal_clv_test_smile
    use qf_equity, only: dp
    implicit none
contains
    pure real(dp) function flat_vol(t,k) result(v)
        real(dp), intent(in) :: t,k
        v=.25_dp
    end function flat_vol
end module normal_clv_test_smile

program test_normal_clv
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,black_price
    use qf_normal_clv
    use normal_clv_test_smile, only: flat_vol
    implicit none
    real(dp), allocatable :: z(:)
    real(dp) :: q(3,1),q2(12,2),x
    integer :: st
    type(normal_clv_model) :: m
    type(normal_clv_slice) :: s
    type(normal_clv_diagnostic) :: d
    type(normal_clv_price_result) :: a,b
    call normal_clv_nodes(3,z,st)
    if (st/=qf_ok.or.maxval(abs(z-[-sqrt(3._dp),0._dp,sqrt(3._dp)]))>1.e-14_dp) error stop 'Hermite'
    q(:,1)=100*exp(-.5_dp*1.3_dp**2+1.3_dp*z)
    call make_normal_clv([1._dp],q,m,st)
    if (st/=qf_ok) error stop 'fit'
    call normal_clv_prepare(m,1._dp,s,st)
    if (st/=qf_ok.or.maxval(abs(normal_clv_map(s,z)-q(:,1)))>1.e-11_dp) error stop 'node exactness'
    d=normal_clv_check(s,100._dp)
    if (abs(d%implied_forward-97.42919_dp)>1.e-5_dp.or.d%negative_probability<.2_dp.or.d%fold_probability<.1_dp) &
        error stop 'diagnose the original folded negative polynomial'
    a=normal_clv_price(qf_call,s,105._dp,.98_dp)
    b=normal_clv_price(qf_put,s,105._dp,.98_dp)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.abs(a%price-b%price-.98_dp*(d%implied_forward-105))>2.e-12_dp) &
        error stop 'raw mean parity'
    call normal_clv_nodes(12,z,st)
    q2(:,1)=100*exp(-.25_dp**2/4+.25_dp*sqrt(.5_dp)*z)
    q2(:,2)=100*exp(-.25_dp**2/2+.25_dp*z)
    call make_normal_clv([.5_dp,1._dp],q2,m,st)
    if (st/=qf_ok) error stop 'two expiries'
    call normal_clv_prepare(m,1._dp,s,st)
    a=normal_clv_price(qf_call,s,103._dp,1._dp)
    if (a%status/=qf_ok.or.abs(a%price-black_price(qf_call,100._dp,103._dp,1._dp,.25_dp))>1.e-7_dp) &
        error stop 'held-out Black call'
    x=normal_clv_conditional_mean(s,2._dp,.5185956241330958_dp)
    if (abs(x-128.517306813_dp)>1.e-7_dp) error stop 'conditional mean check'
    call normal_clv_prepare(m,.75_dp,s,st)
    if (st/=qf_ok.or.maxval(abs(normal_clv_map(s,z)-.5_dp*(q2(:,1)+q2(:,2))))>1.e-10_dp) error stop 'time interpolation'
    call normal_clv_prepare(m,1.1_dp,s,st)
    if (st/=qf_invalid) error stop 'unsupported extrapolation'
    call make_normal_clv_smile([1._dp],[100._dp],[10._dp],[400._dp],9,flat_vol,m,st)
    if (st/=qf_ok) error stop 'flat smile adapter'
    call normal_clv_prepare(m,1._dp,s,st)
    a=normal_clv_price(qf_call,s,112._dp,.98_dp)
    if (a%status/=qf_ok.or.abs(a%price-black_price(qf_call,100._dp,112._dp,.98_dp,.25_dp))>2.e-6_dp) &
        error stop 'smile held-out'
    call make_normal_clv_smile([1._dp],[100._dp],[99._dp],[101._dp],9,flat_vol,m,st)
    if (st==qf_ok) error stop 'unbracketed tails'
    print '(a)', 'Normal CLV: nodes, mapped mean parity, fold and negative mass, European repricing, and OU diagnostic passed.'
end program test_normal_clv
