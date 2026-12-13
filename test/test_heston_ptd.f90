program test_heston_ptd
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired,black_price
    use qf_heston, only: heston_parameters,heston_result,heston_price
    use qf_heston_ptd, only: heston_ptd_bucket,heston_ptd_price,heston_ptd_price_strip
    implicit none
    type(heston_ptd_bucket), parameter :: a=heston_ptd_bucket(1.6_dp,.035_dp,.44_dp,-.72_dp), &
        b=heston_ptd_bucket(3.1_dp,.075_dp,.72_dp,-.35_dp), c=heston_ptd_bucket(.6_dp,.095_dp,.61_dp,-.1_dp)
    real(dp), parameter :: ends(2)=[.5_dp,1._dp],k(3)=[85._dp,100._dp,120._dp]
    real(dp), parameter :: s=100._dp,r=.037_dp,q=.012_dp,v0=.041_dp
    real(dp), parameter :: rk(3)=[19.396187391_dp,9.324662077_dp,2.134923973_dp], &
        rk_reverse(3)=[19.860273637_dp,9.964012045_dp,2.761234622_dp], &
        det_var=.0475855575989_dp
    integer, parameter :: call3(3)=[qf_call,qf_call,qf_call],put3(3)=[qf_put,qf_put,qf_put]
    type(heston_result) :: v,w(3),u(3),p(3),orig(3)
    type(heston_parameters) :: pa
    type(heston_ptd_bucket) :: zd(2),sm(2)
    integer :: unit,ios,n,side,case_id
    real(dp) :: strike,t,ref,err,worst,forward,discount
    character(160) :: header
    n=0
    worst=0
    open(newunit=unit,file='fixtures/heston_ptd_quantlib.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) case_id,side,t,strike,ref
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'bad QuantLib fixture'
        select case(case_id)
        case(1)
            v=heston_ptd_price(side,s,strike,t,r,q,v0,ends,[a,b])
        case(2)
            v=heston_ptd_price(side,s,strike,t,r,q,v0,ends,[b,a])
        case(3)
            v=heston_ptd_price(side,s,strike,t,r,q,v0,ends,[a,a])
        case(4)
            v=heston_ptd_price(side,s,strike,t,r,q,v0,[.25_dp,ends],[c,b,a])
        case default
            error stop 'bad fixture case'
        end select
        if (v%status/=qf_ok) then
            print *,case_id,side,t,strike,v%price,v%estimated_error,v%evaluations,v%status
            error stop 'failed to converge'
        end if
        err=abs(v%price-ref)
        worst=max(worst,err)
        if (err>3.e-7_dp) then
            print *,case_id,side,t,strike,ref,v%price,err
            error stop 'difference from QuantLib'
        end if
        n=n+1
    end do
    close(unit)
    if (n/=280) error stop 'incomplete fixture'

    w=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,ends,[a,b])
    u=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,ends,[b,a])
    p=heston_ptd_price_strip(put3,s,k,1._dp,r,q,v0,ends,[a,b])
    if (any(w%status/=qf_ok) .or. any(u%status/=qf_ok) .or. any(p%status/=qf_ok)) error stop 'strip failed'
    if (maxval(abs(w%price-rk))>3.e-8_dp .or. maxval(abs(u%price-rk_reverse))>3.e-8_dp) error stop 'regime order'
    forward=s*exp(r-q)
    discount=exp(-r)
    if (maxval(abs(w%price-p%price-discount*(forward-k)))>1.e-12_dp) error stop 'put call parity'
    print '(a,i0,a,es12.4)', 'Piecewise Heston: ',n,' QuantLib cases; largest difference ',worst
    print '(a,2f13.8)', 'ATM call under A/B and B/A ',w(2)%price,u(2)%price
    w=heston_ptd_price_strip(call3,s,k,.5_dp,r,q,v0,ends,[a,b])
    u=heston_ptd_price_strip(call3,s,k,.5_dp,r,q,v0,ends,[a,c])
    if (any(w%price/=u%price)) error stop 'knot expiry leaked future regimes'
    u=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,ends,[a,a])
    pa=heston_parameters(v0,a%kappa,a%theta,a%sigma,a%rho)
    orig=heston_price(qf_call,s,k,1._dp,r,q,pa)
    if (any(orig%status/=qf_ok) .or. maxval(abs(u%price-orig%price))>2.e-8_dp) error stop 'constant Heston reduction'
    w=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,[1._dp],[a])
    if (maxval(abs(w%price-u%price))>1.e-10_dp) error stop 'constant bucket split'
    zd=[a,b]
    zd%sigma=0
    u=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,ends,zd)
    if (any(u%status/=qf_ok) .or. any(u%evaluations/=0)) error stop 'deterministic variance branch'
    if (maxval(abs(u%price-black_price(qf_call,forward,k,discount,sqrt(det_var))))>2.e-10_dp) &
        error stop 'deterministic variance reference'
    sm=zd
    sm%sigma=1.e-8_dp
    w=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,ends,sm)
    if (any(w%status/=qf_ok) .or. maxval(abs(w%price-u%price))>1.e-6_dp) error stop 'small vol of vol limit'
    sm=[a,b]
    sm(1)%sigma=0
    zd=[a,b]
    zd(1)%sigma=1.e-8_dp
    u=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,ends,zd)
    w=heston_ptd_price_strip(call3,s,k,1._dp,r,q,v0,ends,sm)
    if (any(w%status/=qf_ok) .or. any(u%status/=qf_ok) .or. maxval(abs(w%price-u%price))>1.e-6_dp) &
        error stop 'mixed deterministic and stochastic segments'
    v=heston_ptd_price(qf_call,s,100._dp,1.1_dp,r,q,v0,ends,[a,b])
    if (v%status/=qf_invalid) error stop 'extrapolated past last bucket'
    v=heston_ptd_price(qf_call,s,100._dp,.5_dp,r,q,v0,[1._dp,.5_dp],[a,b])
    if (v%status/=qf_invalid) error stop 'accepted unsorted regime ends'
    v=heston_ptd_price(qf_call,s,90._dp,0._dp,r,q,v0,ends,[a,b])
    if (v%status/=qf_expired .or. v%price/=10) error stop 'incorrect expired value'
end program
