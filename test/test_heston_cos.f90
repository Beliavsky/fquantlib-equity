program test_heston_cos
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_expired,qf_invalid,qf_put,qf_call,black_price
    use qf_heston, only: heston_parameters,heston_result,heston_cos_price,heston_cos_price_strip,heston_price
    implicit none
    real(dp), parameter :: r=.04_dp,q=.02_dp
    type(heston_parameters) :: p
    type(heston_result) :: a,b,pair(6)
    integer(int64) :: evaluations
    integer :: fallbacks
    real(dp) :: f,df,nan
    p=heston_parameters(.04_dp,1.5_dp,.04_dp,.35_dp,-.65_dp)
    df=exp(-r)
    f=100*exp(r-q)
    call heston_cos_price_strip([qf_put,qf_call,qf_put,qf_call,qf_put,0],100._dp, &
                               [80._dp,80._dp,100._dp,100._dp,110._dp,95._dp],1._dp,r,q,p, &
                               pair,evaluations,fallbacks)
    if (any(pair(:5)%status/=qf_ok).or.pair(6)%status/=qf_invalid) error stop 'mixed COS strip status'
    if (evaluations<24.or.fallbacks/=0) error stop 'healthy strip did not use COS'
    ! QuantLib 1.41 analytic Heston with tighter than $1e-10 reference errors.
    if (abs(pair(1)%price-1.47165213987255_dp)>2.e-8_dp) error stop 'COS wing put reference'
    if (abs(pair(4)%price-8.36925121004523_dp)>2.e-8_dp) error stop 'COS ATM call reference'
    if (abs(pair(2)%price-pair(1)%price-df*(f-80))>1.e-12_dp) error stop 'COS put-call parity'
    a=heston_cos_price(qf_put,100._dp,100._dp,1._dp,r,q,p)
    if (a%status/=qf_ok.or.abs(a%price-pair(3)%price)>1.e-11_dp) error stop 'scalar COS versus strip'
    a=heston_cos_price(qf_call,100._dp,101._dp,.02_dp,r,q,p,terms=16)
    b=heston_price(qf_call,100._dp,101._dp,.02_dp,r,q,p,tolerance=1.e-9_dp)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.abs(a%price-b%price)>1.e-7_dp) error stop 'term cap fallback'
    call heston_cos_price_strip([qf_put],100._dp,[70._dp],1._dp/365,r,q,p,pair(:1),evaluations,fallbacks)
    if (fallbacks/=1.or.pair(1)%status/=qf_ok) error stop 'outside truncation window fallback'

    ! Heavy tails: the 16-sd interval fails its width check, the doubled
    ! interval resolves every strike without the Fourier fallback.
    call heavy(heston_parameters(.06_dp,.7_dp,.05_dp,.8_dp,-.8_dp),2._dp)
    call heavy(heston_parameters(.04645_dp,1.57_dp,.03871_dp,.4673_dp,-.9317_dp),.1_dp)

    ! κ=0 exercises the stable small-κt moment calculation.
    p%kappa=0
    a=heston_cos_price(qf_put,100._dp,95._dp,.05_dp,r,q,p)
    b=heston_price(qf_put,100._dp,95._dp,.05_dp,r,q,p,tolerance=1.e-9_dp)
    if (a%status/=qf_ok.or.b%status/=qf_ok.or.abs(a%price-b%price)>1.e-7_dp) error stop 'zero mean reversion'
    a=heston_cos_price(qf_call,100._dp,95._dp,0._dp,r,q,p)
    if (a%status/=qf_expired.or.a%price/=5) error stop 'expiry'
    p%sigma=0
    a=heston_cos_price(qf_call,100._dp,95._dp,1._dp,r,q,p)
    if (a%status/=qf_ok.or.a%evaluations/=0) error stop 'deterministic variance status'
    if (abs(a%price-black_price(qf_call,f,95._dp,df,.2_dp))>1.e-12_dp) error stop 'deterministic variance'
    nan=ieee_value(0._dp,ieee_quiet_nan)
    a=heston_cos_price(qf_call,100._dp,95._dp,1._dp,r,q,p,width=nan)
    if (a%status/=qf_invalid.or..not.ieee_is_nan(a%price)) error stop 'invalid COS width'
contains
    subroutine heavy(model,t)
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in) :: t
        type(heston_result) :: c(17),ref(17)
        real(dp) :: k(17),fwd
        integer :: sides(17),j
        fwd=100*exp((r-q)*t)
        k=[(65+5*j,j=0,16)]
        sides=merge(qf_call,qf_put,k>=fwd)
        call heston_cos_price_strip(sides,100._dp,k,t,r,q,model,c,evaluations,fallbacks)
        if (fallbacks/=0.or.any(c%status/=qf_ok)) error stop 'heavy-tail COS retry'
        ref=heston_price(sides,100._dp,k,t,r,q,model,tolerance=1.e-12_dp)
        if (any(abs(c%price-ref%price)>1.e-9_dp*max(fwd,k))) error stop 'heavy-tail COS accuracy'
    end subroutine
end program
