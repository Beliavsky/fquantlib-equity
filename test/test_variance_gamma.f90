program test_variance_gamma
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired,black_price
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_price,variance_gamma_strip
    implicit none
    real(dp), parameter :: s=100._dp,r=.04_dp,q=.015_dp
    real(dp), parameter :: k(6)=[90._dp,100._dp,110._dp,90._dp,100._dp,110._dp]
    integer, parameter :: rights(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    type(vg_parameters) :: m
    type(vg_result) :: v,strip(6),reverse(6)
    real(dp) :: strike,t,ref,err,worst(2),f,d
    integer :: j,n,unit,ios,side
    character(160) :: header
    character(42), parameter :: files(2)=[character(42)::'fixtures/variance_gamma_quantlib.csv', &
        'fixtures/variance_gamma_independent.csv']
    worst=0
    do j=1,2
        open(newunit=unit,file=trim(files(j)),status='old',action='read')
        read(unit,'(a)') header
        n=0
        do
            read(unit,*,iostat=ios) side,strike,t,m%sigma,m%nu,m%theta,ref
            if (ios==iostat_end) exit
            if (ios/=0) error stop 'invalid VG oracle fixture'
            v=variance_gamma_price(side,s,strike,t,r,q,m)
            if (v%status/=qf_ok) then
                print *,j,side,strike,t,m,ref,v
                error stop 'VG failed to converge'
            end if
            err=abs(v%price-ref)
            worst(j)=max(worst(j),err)
            if (err>merge(3.e-5_dp,2.e-7_dp,j==1)) then
                print *,j,side,strike,t,m,ref,v,err
                error stop 'VG comparison failed'
            end if
            n=n+1
        end do
        close(unit)
        if (n/=merge(120,70,j==1)) error stop 'missing VG oracle rows'
    end do
    print '(a,2es12.4)', 'Largest Variance Gamma errors vs QuantLib and independent gamma difference: ',worst
    t=1
    f=s*exp((r-q)*t)
    d=exp(-r*t)
    m=vg_parameters(.22_dp,.21_dp,-.28_dp)
    strip=variance_gamma_strip(rights,s,k,t,r,q,m)
    reverse=variance_gamma_strip(rights(6:1:-1),s,k(6:1:-1),t,r,q,m)
    if (any(strip%status/=qf_ok) .or. any(reverse%status/=qf_ok)) error stop 'mixed VG strip'
    if (any(strip%price/=reverse(6:1:-1)%price)) error stop 'VG strip order sensitivity'
    if (maxval(abs(strip(:3)%price-strip(4:)%price-d*(f-k(:3))))>3.e-14_dp) error stop 'VG put-call parity'
    if (minval(strip%evaluations)/=maxval(strip%evaluations)) error stop 'VG strip did not share nodes'
    m%nu=0
    strip=variance_gamma_strip(rights,s,k,t,r,q,m)
    if (any(strip%status/=qf_ok) .or. any(strip%evaluations/=0)) error stop 'VG Black limit'
    if (maxval(abs(strip%price-black_price(rights,f,k,d,m%sigma)))>1.e-13_dp) error stop 'VG Black limit value'
    m=vg_parameters(.55_dp,1.2_dp,1._dp)
    v=variance_gamma_price(qf_call,s,100._dp,1._dp,r,q,m)
    if (v%status/=qf_invalid) error stop 'missing VG risk-neutral exponential moment'
    m=vg_parameters(.22_dp,.21_dp,-.28_dp)
    v=variance_gamma_price(qf_call,s,90._dp,0._dp,r,q,m)
    if (v%status/=qf_expired .or. v%price/=10) error stop 'VG expired payoff'
end program
