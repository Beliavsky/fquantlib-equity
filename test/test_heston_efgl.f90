program test_heston_efgl
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_invalid,qf_ok,qf_expired,bsm_price_greeks
    use qf_heston, only: heston_parameters,heston_result,heston_efgl_price,heston_efgl_price_strip
    implicit none
    type(heston_parameters), parameter :: steep=heston_parameters(.06_dp,.7_dp,.05_dp,.8_dp,-.8_dp)
    type(heston_parameters), parameter :: strong=heston_parameters(.01_dp,.4_dp,.015_dp,1.5_dp,-.85_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1.5_dp,.04_dp,0._dp,-.65_dp)
    type(heston_result) :: out, strip(5), wings(3)
    real(dp), parameter :: r=.04_dp,q=.02_dp
    integer(int64) :: n
    integer :: nf

    ! QuantLib 1.44 adaptive reference; the test must actually use the fitted nodes.
    call heston_efgl_price_strip([qf_call,qf_put,qf_call,qf_put,0],100._dp, &
        [130._dp,100._dp,100._dp,130._dp,100._dp],2._dp,r,q,steep,strip,n,nf)
    if (any(strip(:4)%status/=qf_ok).or.strip(5)%status/=qf_invalid.or.nf/=0) error stop 'fit strip statuses'
    if (abs(strip(1)%price-.664498330969074_dp)>2.e-8_dp) error stop 'steep OTM reference'
    if (abs(strip(2)%price-7.388391241930423_dp)>2.e-8_dp) error stop 'steep put reference'
    if (abs(strip(3)%price-strip(2)%price-100*(exp(-2*q)-exp(-2*r)))>5.e-13_dp) error stop 'fit parity'
    if (n>=4*128_int64+1) error stop 'paired or near-forward nodes were not shared'

    out=heston_efgl_price(qf_put,100._dp,68._dp,91._dp/365,r,q,steep)
    if (out%status/=qf_ok.or.out%evaluations/=129) error stop 'quarterly wing did not fit'
    if (abs(out%price-.12853116797567124_dp)>2.e-8_dp) error stop 'quarterly wing reference'

    call heston_efgl_price_strip([qf_put,qf_call,qf_put],100._dp,[55._dp,100._dp,100._dp],1._dp/365, &
                                r,q,steep,wings,n,nf)
    if (nf/=1.or.any(wings%status/=qf_ok)) error stop 'ultrashort wing guard'
    if (abs(wings(2)%price-.5135898167304057_dp)>2.e-8_dp) error stop 'one-day call'

    out=heston_efgl_price(qf_call,100._dp,130._dp,2._dp,0._dp,0._dp,strong)
    if (out%status/=qf_ok.or.out%evaluations<=129) error stop 'slow-decay fallback'
    ! Independent direct two-probability SciPy quadrature agrees with this reference.
    if (abs(out%price-.017556115239981684_dp)>2.e-8_dp) error stop 'slow-decay witness'

    out=heston_efgl_price(qf_call,100._dp,100._dp,1._dp,r,q,constant)
    if (out%status/=qf_ok.or.out%evaluations/=0) error stop 'constant variance dispatch'
    call compare_black(out%price)
    out=heston_efgl_price(qf_call,100._dp,90._dp,0._dp,r,q,steep)
    if (out%status/=qf_expired.or.out%price/=10._dp) error stop 'expiry dispatch'
    out=heston_efgl_price(qf_call,100._dp,90._dp,1._dp,r,q,steep,-1._dp)
    if (out%status/=qf_invalid) error stop 'invalid tolerance accepted'
    print '(a)', 'Heston fitted quadrature: fitted wings, parity, shared nodes, fallback and limits passed.'
contains
    subroutine compare_black(value)
        use qf_equity, only: bsm_result
        real(dp), intent(in) :: value
        type(bsm_result) :: bs
        bs=bsm_price_greeks(qf_call,100._dp,100._dp,1._dp,r,q,.2_dp)
        if (abs(value-bs%price)>2.e-13_dp) error stop 'Black-Scholes limit'
    end subroutine
end program
