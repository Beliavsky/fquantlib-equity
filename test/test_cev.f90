program test_cev
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_ill_conditioned,black_price
    use qf_cev, only: cev_result,cev_european,cev_spot_european
    implicit none
    real(dp) :: f,k,t,a,b,d,ref,err,worst,spot_err,defect
    real(dp), parameter :: strikes(3)=[80._dp,100._dp,120._dp], &
        calls(3)=[24.1401812244_dp,8.5930873019_dp,1.4712638380_dp], &
        puts(3)=[.2385351844_dp,3.7160297520_dp,15.6187947781_dp]
    type(cev_result) :: v,c(3),p(3),cp,pp
    integer :: unit,ios,n,side
    character(256) :: header
    n=0
    worst=0
    open(newunit=unit,file='fixtures/quantlib_cev.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) side,f,k,t,a,b,d,ref
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'bad CEV fixture'
        v=cev_european(side,f,k,t,a,b,d)
        if (v%status/=qf_ok) error stop 'CEV rejected oracle input'
        err=abs(v%price-ref)
        worst=max(worst,err)
        if (err>3.e-11_dp*max(1._dp,f,k)) then
            print *,side,f,k,t,a,b,d,ref,v%price,err
            error stop 'CEV differs from QuantLib'
        end if
        n=n+1
    end do
    close(unit)
    if (n/=586) error stop 'missing CEV oracle rows'

    c=cev_spot_european(qf_call,100._dp,strikes,1._dp,1.5_dp,.5_dp,.05_dp,0._dp)
    p=cev_spot_european(qf_put,100._dp,strikes,1._dp,1.5_dp,.5_dp,.05_dp,0._dp)
    if (any(c%status/=qf_ok) .or. any(p%status/=qf_ok)) error stop 'elemental spot strip'
    spot_err=max(maxval(abs(c%price-calls)),maxval(abs(p%price-puts)))
    if (spot_err>2.e-9_dp) error stop 'independent spot CEV strip with carry'
    v=cev_spot_european(qf_call,.07_dp,.07_dp,2._dp,.4_dp,.5_dp,.04_dp,.01_dp)
    if (abs(v%mass_at_zero-.6371461326_dp)>2.e-10_dp .or. abs(v%price-.0487067079_dp)>2.e-10_dp) &
        error stop 'spot absorption fixture'

    cp=cev_european(qf_call,100._dp,100._dp,1._dp,.1_dp,.5_dp,exp(-.03_dp))
    pp=cev_european(qf_put,100._dp,100._dp,1._dp,.1_dp,.5_dp,exp(-.03_dp))
    if (abs(cp%price-.3871505443_dp)>1.e-9_dp .or. abs(pp%price-cp%price)>1.e-10_dp) &
        error stop 'large Poisson mean independent check'

    cp=cev_european(qf_call,1._dp,1._dp,1._dp,1._dp,1.5_dp,exp(-.03_dp))
    pp=cev_european(qf_put,1._dp,1._dp,1._dp,1._dp,1.5_dp,exp(-.03_dp))
    defect=exp(-2.03_dp)
    if (abs(cp%price-.2430165226_dp)>1.e-10_dp .or. abs(pp%price-.3743520437_dp)>1.e-10_dp .or. &
        abs(cp%price-pp%price+defect)>1.e-12_dp .or. cp%mass_at_zero/=0) error stop 'martingale defect'
    v=cev_european(qf_call,1._dp,0._dp,1._dp,1._dp,1.5_dp,exp(-.03_dp))
    if (abs(v%price-exp(-.03_dp)+defect)>1.e-12_dp) error stop 'strict local martingale mean'

    v=cev_european(qf_put,100._dp,120._dp,.65_dp,.25_dp,1._dp,.99_dp)
    ref=black_price(qf_put,100._dp,120._dp,.99_dp,.25_dp*sqrt(.65_dp))
    if (v%status/=qf_ok .or. v%price/=ref .or. v%mass_at_zero/=0) error stop 'beta=1 Black branch'
    v=cev_spot_european(qf_call,100._dp,100._dp,1._dp,.2_dp,1._dp,.05_dp,.02_dp)
    ref=black_price(qf_call,100._dp*exp(.03_dp),100._dp,exp(-.05_dp),.2_dp)
    if (abs(v%price-ref)>1.e-12_dp) error stop 'spot Black limit'
    v=cev_european(qf_put,0._dp,120._dp,.65_dp,.25_dp,.5_dp,.99_dp)
    if (v%status/=qf_ok .or. v%price/=120*.99_dp .or. v%mass_at_zero/=1) error stop 'absorbed at valuation'
    v=cev_european(qf_put,100._dp,120._dp,0._dp,.25_dp,.5_dp,1._dp)
    if (v%status/=qf_ok .or. v%price/=20 .or. v%mass_at_zero/=0) error stop 'expiry'
    v=cev_european(qf_put,100._dp,120._dp,1._dp,0._dp,.5_dp,.99_dp)
    if (v%status/=qf_ok .or. v%price/=20*.99_dp) error stop 'zero diffusion'
    v=cev_european(qf_call,100._dp,100._dp,1._dp,.001_dp,.999_dp,.99_dp)
    if (v%status/=qf_ill_conditioned .or. .not. ieee_is_nan(v%price)) error stop 'noncentrality bound'
    v=cev_european(qf_put,100._dp,-1._dp,1._dp,.25_dp,.5_dp,.99_dp)
    if (v%status/=qf_invalid .or. .not. ieee_is_nan(v%price)) error stop 'invalid strike'
    print '(a,i0,a,es11.3)', 'CEV: ',n,' QuantLib prices; largest absolute difference ',worst
    print '(a,es11.3)', 'Spot carry strip independent maximum error ',spot_err
end program
