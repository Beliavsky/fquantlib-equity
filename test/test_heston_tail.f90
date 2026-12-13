program test_heston_tail
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_expired,qf_call,qf_put,black_price
    use qf_heston, only: heston_parameters,heston_result,heston_tail_price,heston_tail_price_strip, &
                         heston_price_strip
    implicit none
    type(heston_parameters) :: p
    type(heston_result) :: rows(7),a,b(1),outs(3)
    real(dp), parameter :: strikes(7)=[130._dp,70._dp,100._dp,70._dp,80._dp,130._dp,100._dp]
    integer, parameter :: sides(7)=[qf_call,qf_put,qf_call,qf_call,0,qf_put,qf_put]
    real(dp) :: bad,r,q
    integer :: fallbacks, old_fallbacks
    integer(int64) :: evaluations, old_evals

    p=heston_parameters(.01_dp,.4_dp,.015_dp,1.5_dp,-.85_dp)
    call heston_tail_price_strip(sides,100._dp,strikes,2._dp,0._dp,0._dp,p,rows,evaluations,fallbacks)
    if (fallbacks/=0.or.evaluations<1) error stop 'slow-decay case was not priced together by tail correction'
    if (rows(5)%status/=qf_invalid.or..not.ieee_is_nan(rows(5)%price)) error stop 'invalid row'
    if (any(rows([1,2,3,4,6,7])%status/=qf_ok)) error stop 'valid rows'
    if (maxval(abs(rows([1,3,4])%price-[.017556115239981684_dp,1.583475753683799_dp, &
            30.435265999774973_dp]))>2.e-8_dp) error stop 'reference from QuantLib AsymptoticChF'
    if (maxval(abs(rows([1,3,4])%price-rows([6,7,2])%price-[-30._dp,0._dp,30._dp]))>2.e-12_dp) &
        error stop 'unsorted put-call parity'
    a=heston_tail_price(qf_call,100._dp,100._dp,2._dp,0._dp,0._dp,p,tolerance=1.e-11_dp)
    if (a%status/=qf_ok.or.a%evaluations<1.or.abs(a%price-rows(3)%price)>2.e-8_dp) error stop 'scalar tight'
    a=heston_tail_price(qf_put,100._dp,105._dp,0._dp,0._dp,0._dp,p)
    if (a%status/=qf_expired.or.a%price/=5._dp) error stop 'expiry'

    r=.04_dp
    q=.02_dp
    p=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.6_dp)
    a=heston_tail_price(qf_call,100._dp,100._dp,1._dp,r,q,p)
    if (a%status/=qf_ok.or.a%evaluations/=0) error stop 'deterministic path'
    if (abs(a%price-black_price(qf_call,100._dp*exp(r-q),100._dp,exp(-r),.2_dp))>2.e-13_dp) &
        error stop 'deterministic limit'
    p%sigma=.00005_dp
    call heston_price_strip([qf_call],100._dp,[100._dp],1._dp,r,q,p,b,old_evals,old_fallbacks, &
                             1.e-9_dp,fast_quadrature=.true.)
    call heston_tail_price_strip([qf_call],100._dp,[100._dp],1._dp,r,q,p,rows(:1),evaluations,fallbacks)
    if (fallbacks/=1.or.evaluations/=old_evals.or.rows(1)%status/=qf_ok.or.rows(1)%price/=b(1)%price) &
        error stop 'small vol-of-vol routes unchanged'

    p=heston_parameters(.06_dp,.7_dp,.05_dp,.8_dp,-.8_dp)
    call heston_tail_price_strip([qf_call,qf_put,qf_call],100._dp,[95._dp,95._dp,110._dp],1._dp/365,r,q,p, &
                                  outs,evaluations,fallbacks)
    if (fallbacks/=3.or.any(outs%status/=qf_ok)) error stop 'one-day profiles go directly to Fourier'
    bad=ieee_value(0._dp,ieee_quiet_nan)
    a=heston_tail_price(qf_call,100._dp,100._dp,1._dp,r,q,p,tolerance=bad)
    if (a%status/=qf_invalid) error stop 'invalid tolerance'
    p%rho=1._dp
    a=heston_tail_price(qf_call,100._dp,100._dp,1._dp,r,q,p)
    if (a%status/=qf_invalid) error stop 'singular correlation'
    print '(a)', 'Heston tail: analytic witness, parity, expiry, deterministic limit and fallback passed.'
end program test_heston_tail
