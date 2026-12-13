program test_h1_hw
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_ok,qf_expired,qf_invalid,qf_no_convergence,qf_call,qf_put
    use qf_heston, only: h1_hw_price,h1_hw_price_strip,heston_hw_price,heston_price, &
        heston_result,heston_parameters,heston_hw_rate_parameters
    use qf_bsm_hull_white, only: bsm_hw_price,bsm_hw_result,bsm_hw_parameters
    implicit none
    real(dp), parameter :: spot=100._dp,r=.02_dp,q=0._dp
    integer :: iu,ios,i,n,j,days,fall
    integer :: sides(10)
    integer(int64) :: neval
    real(dp) :: t,rho,k(10),ref(10),max_err,max_scalar
    type(heston_parameters) :: p
    type(heston_hw_rate_parameters) :: hw
    type(heston_result) :: strip(10),s,base
    type(bsm_hw_result) :: black
    p=heston_parameters(.05_dp,.3_dp,.05_dp,.3_dp,-.3_dp)
    open(newunit=iu,file='fixtures/h1_hw.csv',action='read',status='old')
    read(iu,*)
    n=0
    max_err=0
    max_scalar=0
    do
        do i=1,10
            read(iu,*,iostat=ios) days,p%sigma,hw%mean_reversion,hw%rate_vol,rho,sides(i),k(i),ref(i)
            if (ios/=0) exit
        end do
        if (is_iostat_end(ios) .and. i==1) exit
        if (ios/=0) error stop 'truncated fixture'
        t=real(days,dp)/365
        do j=1,2
            call h1_hw_price_strip(sides,spot,k,t,r,q,p,hw,rho,strip,neval,fall,fast_quadrature=j==2)
            if (any(strip%status/=qf_ok) .or. fall/=0 .or. neval<=0) error stop 'shared strip'
            max_err=max(max_err,maxval(abs(strip%price-ref)))
            if (maxval(abs(strip(:5)%price-strip(6:)%price-(spot-k(:5)*exp(-r*t))))>1.e-11_dp) error stop 'parity'
        end do
        do i=1,size(k)
            s=h1_hw_price(sides(i),spot,k(i),t,r,q,p,hw,rho)
            if (s%status/=qf_ok) error stop 'scalar status'
            max_scalar=max(max_scalar,abs(s%price-strip(i)%price))
        end do
        n=n+size(k)
    end do
    close(iu)
    print '(a,i0,a,es13.5,a,es13.5)', 'QuantLib H1 rows: ',n,', max error: ',max_err,', scalar/strip: ',max_scalar
    if (n/=240 .or. max_err>1.e-8_dp .or. max_scalar>1.e-8_dp) error stop 'H1 references'

    p%sigma=.3_dp
    hw=heston_hw_rate_parameters(.01_dp,.01_dp)
    t=10
    s=h1_hw_price(qf_call,spot,100._dp,t,r,q,p,hw,0._dp)
    base=heston_hw_price(qf_call,spot,100._dp,t,r,q,p,hw)
    if (s%status/=qf_ok .or. s%price/=base%price) error stop 'zero correlation'
    hw%rate_vol=0
    s=h1_hw_price(qf_call,spot,100._dp,t,r,q,p,hw,.6_dp)
    base=heston_price(qf_call,spot,100._dp,t,r,q,p)
    if (s%status/=qf_ok .or. s%price/=base%price) error stop 'zero rate volatility'

    hw=heston_hw_rate_parameters(.4671490165538_dp,.01_dp)
    s=h1_hw_price(qf_call,spot,100._dp,t,r,q,p,hw,.6_dp)
    if (s%status/=qf_ok .or. abs(s%price-33.52028692683851_dp)>3.e-9_dp) error stop 'coincident decay rates'
    hw%mean_reversion=0
    s=h1_hw_price(qf_call,spot,100._dp,t,r,q,p,hw,.6_dp)
    if (s%status/=qf_ok .or. abs(s%price-35.74697350861886_dp)>3.e-9_dp) error stop 'zero rate mean reversion'

    p%sigma=0
    do i=qf_put,qf_call,2
        s=h1_hw_price(i,spot,100._dp,t,r,q,p,hw,.6_dp)
        black=bsm_hw_price(i,spot,100._dp,t,r,q,bsm_hw_parameters(sqrt(p%v0),0._dp,.01_dp,.6_dp))
        if (s%status/=qf_ok .or. abs(s%price-black%price)>1.e-12_dp) error stop 'Black-Scholes/Hull-White limit'
    end do
    s=h1_hw_price(qf_put,90._dp,100._dp,0._dp,r,q,p,hw,.6_dp)
    if (s%status/=qf_expired .or. s%price/=10) error stop 'expiry'
    s=h1_hw_price(qf_put,90._dp,100._dp,t,r,q,p,hw,-.1_dp)
    if (s%status/=qf_invalid) error stop 'negative correlation'
    s=h1_hw_price(qf_put,90._dp,100._dp,t,r,q,p,hw,.99_dp)
    if (s%status/=qf_invalid) error stop 'invalid correlation matrix'
    p%sigma=.3_dp
    p%v0=p%theta-p%sigma**2/(8*p%kappa)
    s=h1_hw_price(qf_call,spot,100._dp,t,r,q,p,hw,.6_dp)
    if (s%status/=qf_no_convergence) error stop 'singular fit should be explicit'
    s=h1_hw_price(qf_call,spot,100._dp,t,r,q,p,hw,0._dp)
    if (s%status/=qf_ok) error stop 'independent case bypasses fit'
end program test_h1_hw
