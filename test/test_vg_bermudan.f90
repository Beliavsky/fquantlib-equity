program test_vg_bermudan
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_variance_gamma, only: vg_parameters
    use qf_vg_bermudan, only: vg_bermudan_result,vg_bermudan_price,vg_bermudan_strip
    implicit none
    type(exercise_schedule) :: one,quarter,zero,none,today,monthly
    type(vg_parameters) :: m
    type(vg_bermudan_result) :: a,b,c,x(6),coarse(6),p(6),noearly(6),quarterly(6)
    integer, parameter :: sides(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put]
    real(dp), parameter :: strikes(6)=[85._dp,100._dp,120._dp,85._dp,100._dp,120._dp]
    real(dp) :: s,k,u,t,r,q,euro,berm,boundary,maxcoarse,maxfine,h
    integer :: i,side,n,j,unit,ios,status
    character(160) :: header

    maxcoarse=0
    maxfine=0
    n=0
    open(newunit=unit,file='fixtures/vg_bermudan_reference.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) side,s,k,u,t,r,q,m%sigma,m%nu,m%theta,euro,berm,boundary
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Invalid VG reference'
        call make_exercise_schedule([u],one,status)
        if (status/=qf_ok) error stop 'Invalid one-date schedule'
        a=vg_bermudan_price(side,s,k,t,r,q,m,one,half_points=128)
        b=vg_bermudan_price(side,s,k,t,r,q,m,one,half_points=768)
        if (a%status/=qf_ok .or. b%status/=qf_ok) then
            print *,n,side,s,k,r,q,m,a,b
            error stop 'Bermudan VG one-date convergence'
        end if
        if (abs(b%european-euro)>1.e-6_dp .or. b%price<b%european) error stop 'European value'
        maxcoarse=max(maxcoarse,abs(a%price-berm))
        maxfine=max(maxfine,abs(b%price-berm))
        n=n+1
    end do
    close(unit)
    if (n/=12) error stop 'Missing VG reference rows'
    print '(a,2es13.4)', 'One-date max error vs density quadrature, coarse/fine: ',maxcoarse,maxfine
    if (maxfine>6.e-4_dp .or. maxfine>maxcoarse/3) error stop 'One-date prices or grid refinement'

    call make_exercise_schedule([real(dp)::],none,status)
    call make_exercise_schedule([.5_dp],one,status)
    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],quarter,status)
    call make_exercise_schedule([(i/12._dp,i=1,11)],monthly,status)
    call make_exercise_schedule([0._dp],zero,status)
    call make_exercise_schedule([0._dp,.25_dp,.5_dp,.75_dp],today,status)
    m=vg_parameters(.22_dp,.21_dp,-.28_dp)
    x=vg_bermudan_strip(sides,100._dp,strikes,1._dp,.06_dp,.035_dp,m,one,half_points=768)
    quarterly=vg_bermudan_strip(sides,100._dp,strikes,1._dp,.06_dp,.035_dp,m,quarter,half_points=768)
    p=vg_bermudan_strip(sides,100._dp,strikes,1._dp,.06_dp,.035_dp,m,monthly,half_points=768)
    coarse=vg_bermudan_strip(sides,100._dp,strikes,1._dp,.06_dp,.035_dp,m,quarter,half_points=128)
    noearly=vg_bermudan_strip(sides,100._dp,strikes,1._dp,.06_dp,.035_dp,m,none)
    if (any(x%status/=qf_ok) .or. any(quarterly%status/=qf_ok) .or. any(p%status/=qf_ok) .or. &
        any(coarse%status/=qf_ok) .or. any(noearly%status/=qf_ok)) error stop 'Mixed VG strip'
    ! Scalar vs vector evaluation of discount factors can differ by an ulp.
    if (any(abs(noearly%price-x%european)>128*epsilon(1._dp)*max(1._dp,abs(x%european)))) &
        error stop 'Expiry-only value'
    if (any(noearly%grid_points/=0)) error stop 'Expiry-only shortcut'
    if (any(x%price>quarterly%price+1.e-9_dp) .or. any(quarterly%price>p%price+1.e-9_dp)) &
        error stop 'Nested exercise schedules'
    open(newunit=unit,file='fixtures/vg_bermudan_quarterly.csv',status='old',action='read')
    read(unit,'(a)') header
    maxcoarse=0
    maxfine=0
    do j=1,6
        read(unit,*) side,s,k,berm
        if (side/=sides(j) .or. k/=strikes(j) .or. s/=100) error stop 'Fixture ordering'
        maxcoarse=max(maxcoarse,abs(coarse(j)%price-berm))
        maxfine=max(maxfine,abs(quarterly(j)%price-berm))
    end do
    close(unit)
    print '(a,2es13.4)', 'Quarterly max error vs density convolution, coarse/fine: ',maxcoarse,maxfine
    if (maxfine>6.e-4_dp .or. maxfine>maxcoarse/3) error stop 'Quarterly prices or grid refinement'
    do j=1,6
        a=vg_bermudan_price(sides(j),100._dp,strikes(j),1._dp,.06_dp,.035_dp,m,quarter,half_points=768)
        if (abs(a%price-quarterly(j)%price)>2.e-12_dp) error stop 'Strip differs from scalar'
    end do
    a=vg_bermudan_price(qf_call,100._dp,80._dp,1._dp,.06_dp,0._dp,m,quarter)
    if (a%status/=qf_ok .or. a%price/=a%european .or. a%grid_points/=0) error stop 'No-dividend American call limit'
    a=vg_bermudan_price(qf_put,100._dp,110._dp,1._dp,0._dp,.015_dp,m,quarter)
    if (a%status/=qf_ok .or. a%price/=a%european) error stop 'Zero-rate put limit'
    a=vg_bermudan_price(qf_put,90._dp,140._dp,1._dp,.06_dp,.015_dp,m,zero)
    if (a%status/=qf_ok .or. a%price/=50 .or. a%grid_points/=0) error stop 'Time-zero exercise'
    a=vg_bermudan_price(qf_put,90._dp,140._dp,1._dp,.06_dp,.015_dp,m,today)
    if (a%status/=qf_ok .or. a%price/=50 .or. a%grid_points<=0) error stop 'Time zero and later exercise'
    a=vg_bermudan_price(qf_put,100._dp,110._dp,0._dp,.06_dp,.015_dp,m)
    if (a%status/=qf_expired .or. a%price/=10) error stop 'Expiry payoff'
    a=vg_bermudan_price(qf_put,100._dp,110._dp,0._dp,.06_dp,.015_dp,m,quarter)
    if (a%status/=qf_invalid) error stop 'Invalid dates'
    a=vg_bermudan_price(qf_put,100._dp,110._dp,1._dp,.06_dp,.015_dp,vg_parameters(.6_dp,1._dp,1._dp),quarter)
    if (a%status/=qf_invalid) error stop 'Invalid exponential moment'
    a=vg_bermudan_price(qf_put,100._dp,110._dp,1._dp,.06_dp,.015_dp,m,quarter,half_points=1024)
    if (a%status/=qf_invalid) error stop 'Unbounded grid size'
    a=vg_bermudan_price(qf_put,100._dp,170._dp,1._dp,.06_dp,.015_dp,m,quarter,log_span=.3_dp)
    if (a%status/=qf_invalid) error stop 'Spot outside grid'
    m=vg_parameters(0._dp,.3_dp,0._dp)
    b=vg_bermudan_price(qf_put,90._dp,120._dp,1._dp,.06_dp,.015_dp,m,quarter)
    h=.25_dp
    if (b%status/=qf_ok .or. abs(b%price-exp(-.06_dp*h)*(120-90*exp(.045_dp*h)))>1.e-12_dp) &
        error stop 'Deterministic maximum on the schedule'
    c=vg_bermudan_price(qf_put,90._dp,120._dp,1._dp,.06_dp,.015_dp,m,today)
    if (c%status/=qf_ok .or. c%price/=30) error stop 'Deterministic exercise now'
end program test_vg_bermudan
