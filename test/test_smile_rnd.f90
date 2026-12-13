module rnd_test_discounted_premium
    use qf_equity, only: dp,black_price
    implicit none
contains
    pure real(dp) function premium(side,k) result(p)
        integer, intent(in) :: side
        real(dp), intent(in) :: k
        p=black_price(side,100._dp,k,1._dp,.2_dp)
    end function premium
    pure real(dp) function bad(side,k) result(p)
        integer, intent(in) :: side
        real(dp), intent(in) :: k
        p=premium(side,k)+.25_dp*(1+cos(.4_dp*(k-100)))
    end function bad
end module rnd_test_discounted_premium

program test_smile_rnd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_put,qf_call,qf_ok,qf_outside_bounds,normal_quantile
    use qf_smile_rnd
    use rnd_test_discounted_premium
    implicit none
    type(smile_rnd) :: m
    type(rnd_result) :: r,b
    type(rnd_probability) :: p
    real(dp) :: lo,hi,pmin,pmax,expected
    integer :: st
    call fit_smile_rnd(premium,100._dp,.2_dp,1._dp,1000._dp,m,st)
    if (st/=qf_ok) error stop 'flat fit'
    call smile_rnd_range(m,lo,hi,pmin,pmax,st)
    if (st/=qf_ok.or.abs(lo-100*exp(-1.62_dp))>1.e-6_dp.or.abs(hi-100*exp(1.58_dp))>1.e-5_dp) &
        error stop 'support endpoints'
    r=smile_rnd_quantile(m,.01_dp)
    expected=100*exp(-.02_dp+.2_dp*normal_quantile(.01_dp))
    if (r%status/=qf_ok.or.abs(r%value-expected)>1.e-7_dp) error stop 'independent Black quantile'
    r=smile_rnd_tail_quantile(m,1.e-15_dp,qf_call)
    expected=100*exp(-.02_dp-.2_dp*normal_quantile(1.e-15_dp))
    if (r%status/=qf_ok.or.abs(r%value-expected)>2.e-6_dp) error stop 'stable upper probability'
    p=smile_rnd_probability(premium,100._dp,r%value)
    if (p%status/=qf_ok.or.abs(p%survival/1.e-15_dp-1)>1.e-6_dp) error stop 'tail roundtrip'
    r=smile_rnd_tail_quantile(m,1.e-18_dp,qf_call,allow_saturation=.true.)
    if (r%status/=qf_outside_bounds.or.r%value/=hi) error stop 'marked saturation'
    r=smile_rnd_quantile(m,1.e-18_dp)
    if (r%status/=qf_outside_bounds.or..not.ieee_is_nan(r%value)) error stop 'no silent saturation'
    b=smile_rnd_density(premium,100._dp)
    if (b%status/=qf_ok.or.abs(b%value-.01984762737385_dp)>1.e-5_dp) error stop 'density in strike units'
    call fit_smile_rnd(premium,100._dp,.2_dp,95._dp,105._dp,m,st)
    if (st/=qf_ok) error stop 'bounded support fit'
    r=smile_rnd_quantile(m,.01_dp)
    if (r%status/=qf_outside_bounds) error stop 'unobserved tails'
    call fit_smile_rnd(bad,100._dp,.2_dp,70._dp,130._dp,m,st)
    if (st==qf_ok) error stop 'nonmonotone CDF must be rejected'
    print '(a)', 'Smile RND: Black quantiles, stable survival, density units, explicit truncation and CDF rejection passed.'
end program test_smile_rnd
