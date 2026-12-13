program test_heston_hw
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_bsm_hull_white, only: bsm_hw_price,bsm_hw_parameters,bsm_hw_result
    use qf_heston, only: heston_hw_price,heston_hw_price_strip,heston_hw_rate_parameters, &
        heston_price,heston_price_strip,heston_parameters,heston_result
    implicit none
    integer :: iu,ios,j,days,groups,fallback,nside,nfail
    integer(int64) :: evaluations,base_evaluations
    integer :: sides(10)
    real(dp) :: r,q,t,k(10),ref(10),max_error,x,effective,check,scalar_error
    type(heston_parameters) :: p
    type(heston_hw_rate_parameters) :: hw
    type(heston_result) :: rows(10),fast(10),ordinary(10),scalar
    type(bsm_hw_result) :: black

    open(newunit=iu,file='fixtures/heston_hw.csv',action='read',status='old')
    read(iu,*)
    max_error=0
    scalar_error=0
    nfail=0
    groups=0
    do
        do j=1,10
            read(iu,*,iostat=ios) days,r,q,p%v0,p%kappa,p%theta,p%sigma,p%rho,hw%mean_reversion,hw%rate_vol, &
                sides(j),k(j),ref(j)
            if (ios /= 0) exit
        end do
        if (is_iostat_end(ios) .and. j==1) exit
        if (ios/=0) error stop 'incomplete fixture'
        t=real(days,dp)/365
        call heston_hw_price_strip(sides,100._dp,k,t,r,q,p,hw,rows,evaluations,fallback)
        if (any(rows%status/=qf_ok)) error stop 'strip status'
        if (evaluations<=0 .or. fallback/=0) error stop 'not shared strip'
        call heston_hw_price_strip(sides,100._dp,k,t,r,q,p,hw,fast,evaluations,fallback,fast_quadrature=.true.)
        if (any(fast%status/=qf_ok)) error stop 'fast strip status'
        max_error=max(max_error,maxval(abs(rows%price-ref)),maxval(abs(fast%price-ref)))
        nfail=nfail+fallback
        groups=groups+1
        do j=1,10
            scalar=heston_hw_price(sides(j),100._dp,k(j),t,r,q,p,hw)
            if (scalar%status/=qf_ok) error stop 'scalar status'
            scalar_error=max(scalar_error,abs(rows(j)%price-scalar%price))
        end do
        if (maxval(abs(rows(1:5)%price-rows(6:10)%price-(100*exp(-q*t)-k(1:5)*exp(-r*t))))>1.e-12_dp) &
            error stop 'put-call parity'
        if (hw%rate_vol==0) then
            call heston_price_strip(sides,100._dp,k,t,r,q,p,ordinary,base_evaluations,fallback)
            if (any(ordinary%price/=rows%price)) error stop 'zero rate volatility strip'
            if (any(ordinary%estimated_error/=rows%estimated_error)) error stop 'zero rate volatility error'
            scalar=heston_price(sides(1),100._dp,k(1),t,r,q,p)
            if (abs(scalar%price-rows(1)%price)>1.e-8_dp) error stop 'zero rate volatility scalar'
        end if
    end do
    close(iu)
    print '(a,i0,a,es14.6)', 'QuantLib rows: ',groups*10,', max absolute error: ',max_error
    print '(a,es14.6,a,i0)', 'Scalar vs strip max: ',scalar_error,', individual fallbacks from fast strip: ',nfail
    if (groups/=48 .or. max_error>2.e-7_dp .or. scalar_error>1.e-8_dp) error stop 'hybrid fixture accuracy'

    ! Constant and mean-reverting deterministic equity variance, including Ho-Lee a=0.
    hw=heston_hw_rate_parameters(0._dp,.07_dp)
    t=7
    r=.035_dp
    q=.013_dp
    do j=1,3
        p=heston_parameters(.09_dp,1.25_dp,.04_dp,0._dp,-.65_dp)
        if (j==1) p%theta=p%v0
        if (j==3) p%v0=0
        x=p%kappa*t
        effective=sqrt(p%theta+(p%v0-p%theta)*(1-exp(-x))/x)
        do nside=qf_put,qf_call,2
            black=bsm_hw_price(nside,100._dp,110._dp,t,r,q, &
                bsm_hw_parameters(effective,hw%mean_reversion,hw%rate_vol,0._dp))
            scalar=heston_hw_price(nside,100._dp,110._dp,t,r,q,p,hw)
            if (scalar%status/=qf_ok .or. black%status/=qf_ok) error stop 'Black limit status'
            if (abs(scalar%price-black%price)>1.e-12_dp .or. scalar%evaluations/=0) error stop 'Black limit'
        end do
    end do
    ! Absorbing zero variance still leaves time value from rate shocks.
    p=heston_parameters(0._dp,0._dp,0._dp,.5_dp,-.7_dp)
    scalar=heston_hw_price(qf_call,100._dp,100._dp,t,0._dp,0._dp,p,hw)
    black=bsm_hw_price(qf_call,100._dp,100._dp,t,0._dp,0._dp,bsm_hw_parameters(0._dp,0._dp,.07_dp,0._dp))
    if (scalar%status/=qf_ok .or. scalar%price<=0) error stop 'rate-only option time value'
    if (abs(scalar%price-black%price)>1.e-12_dp) error stop 'rate-only price'
    scalar=heston_hw_price(qf_put,90._dp,100._dp,0._dp,r,q,p,hw)
    if (scalar%status/=qf_expired .or. scalar%price/=10) error stop 'expiry'
    hw%rate_vol=-.1_dp
    scalar=heston_hw_price(qf_put,90._dp,100._dp,t,r,q,p,hw)
    if (scalar%status/=qf_invalid) error stop 'invalid rate volatility'
    call heston_hw_price_strip(sides,100._dp,k,t,r,q,p,hw,rows,evaluations,fallback)
    if (any(rows%status/=qf_invalid) .or. evaluations/=0 .or. fallback/=0) error stop 'invalid strip'
    hw=heston_hw_rate_parameters(ieee_value(0._dp,ieee_quiet_nan),.1_dp)
    scalar=heston_hw_price(qf_call,90._dp,100._dp,t,r,q,p,hw)
    if (scalar%status/=qf_invalid) error stop 'nonfinite rate parameter'
    hw=heston_hw_rate_parameters(.12_dp,.04_dp)
    p=heston_parameters(.04_dp,1.25_dp,.04_dp,.34_dp,-.65_dp)
    scalar=heston_hw_price(qf_call,100._dp,100._dp,7._dp,r,q,p,hw)
    black=bsm_hw_price(qf_call,100._dp,100._dp,7._dp,r,q,bsm_hw_parameters(.2_dp,.12_dp,.04_dp,0._dp))
    ordinary(1)=heston_price(qf_call,100._dp,100._dp,7._dp,r,q,p)
    check=scalar%price-ordinary(1)%price
    if (scalar%status/=qf_ok .or. check<=0 .or. abs(scalar%price-black%price)<.01_dp) error stop 'nontrivial hybrid'
end program test_heston_hw
