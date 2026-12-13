program test_vg_bermudan_dated
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,make_discount_curve,curve_before_valuation,curve_beyond_last_pillar, &
        curve_valuation_mismatch
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_discount_strip
    use qf_vg_bermudan, only: vg_bermudan_result,vg_bermudan_dated_price,vg_bermudan_dated_strip,vg_bermudan_strip
    implicit none
    type(discount_curve) :: r,y,short,ext,other,flat_r,flat_y,extra_r
    type(exercise_schedule) :: float_ex
    type(vg_bermudan_result) :: a,b,z(6),plain(6),group(3)
    type(vg_result) :: option0(6)
    type(vg_parameters), parameter :: model=vg_parameters(.22_dp,.21_dp,-.28_dp)
    integer, parameter :: rights(6)=[qf_call,qf_call,qf_call,qf_put,qf_put,qf_put],dq=91
    real(dp), parameter :: k(6)=[85._dp,100._dp,120._dp,85._dp,100._dp,120._dp]
    real(dp), parameter :: rates(4)=[.01_dp,.105_dp,-.025_dp,.16_dp],ys(4)=[.01_dp,.10_dp,.04_dp,.025_dp]
    integer :: asof,mid,end_day,quarter(4),side,n,j,st,unit,exo,expo,ios
    real(dp) :: strike,r0,r1,y0,y1,european,berm,bound,t,h,max_one,max_quarter,rf(4),yf(4),old_euro
    character(160) :: header

    asof=iso_day('2028-01-01')
    mid=iso_day('2028-07-01')
    end_day=iso_day('2028-12-31')
    if (mid-asof/=182 .or. end_day-asof/=365) error stop 'Leap-year dates'
    max_one=0
    n=0
    open(newunit=unit,file='fixtures/vg_dated_one_date.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) side,strike,exo,expo,r0,r1,y0,y1,european,berm,bound
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Dated one-date fixture malformed'
        call make_discount_curve(asof,[asof+exo,asof+expo],[r0,r1],r,st)
        if (st/=qf_ok) error stop 'Rate curve'
        call make_discount_curve(asof,[asof+exo,asof+expo],[y0,y1],y,st)
        if (st/=qf_ok) error stop 'Yield curve'
        a=vg_bermudan_dated_price(side,100._dp,strike,asof+expo,r,y,model,[asof+exo],half_points=768)
        if (a%status/=qf_ok .or. abs(a%european-european)>1.e-7_dp) error stop 'Dated VG European anchor'
        max_one=max(max_one,abs(a%price-berm))
        if (mod(n,3)==0) old_euro=a%european
        if (a%european/=old_euro) error stop 'Earlier pillars changed European anchor'
        group(mod(n,3)+1)=a
        if (n==2) then
            if (group(3)%price-group(2)%price<.25_dp) error stop 'Rate and yield timing did not matter'
            print '(a,3f13.8)', 'ATM put flat, front-loaded carry, back-loaded carry: ',group%price
        end if
        n=n+1
    end do
    close(unit)
    if (n/=12 .or. max_one>6.e-4_dp) error stop 'Dated one-date accuracy'
    print '(a,es13.4)', 'Dated one-date max error vs density quadrature: ',max_one

    ! Equal VG clock increments but different deterministic carry on
    ! every interval. Cached kernels may not be reused just by tenor.
    h=real(dq,dp)/365
    do j=1,4
        quarter(j)=asof+j*dq
        rf(j)=exp(-h*sum(rates(:j)))
        yf(j)=exp(-h*sum(ys(:j)))
    end do
    call make_discount_curve(asof,quarter,rf,r,st)
    call make_discount_curve(asof,quarter,yf,y,st)
    z=vg_bermudan_dated_strip(rights,100._dp,k,quarter(4),r,y,model,quarter(:3),half_points=768)
    if (any(z%status/=qf_ok)) error stop 'Nonflat quarterly strip'
    max_quarter=0
    open(newunit=unit,file='fixtures/vg_dated_quarterly.csv',status='old',action='read')
    read(unit,'(a)') header
    do j=1,6
        read(unit,*) side,strike,berm
        if (side/=rights(j) .or. strike/=k(j)) error stop 'Unexpected fixture order'
        max_quarter=max(max_quarter,abs(z(j)%price-berm))
        a=vg_bermudan_dated_price(side,100._dp,strike,quarter(4),r,y,model,quarter(:3),half_points=768)
        if (a%status/=qf_ok .or. abs(a%price-z(j)%price)>2.e-12_dp) error stop 'Dated scalar/strip difference'
    end do
    close(unit)
    print '(a,es13.4)', 'Dated quarterly max error vs density convolution: ',max_quarter
    if (max_quarter>7.e-4_dp) error stop 'Dated quarterly accuracy'

    ! An additional pillar with a different intra-interval slope leaves
    ! prices unchanged when factors agree at all decision dates and expiry.
    call make_discount_curve(asof,[asof+20,quarter],[exp(-.02_dp),rf],extra_r,st)
    if (st/=qf_ok) error stop 'Extra pillar curve'
    plain=vg_bermudan_dated_strip(rights,100._dp,k,quarter(4),extra_r,y,model,quarter(:3),half_points=768)
    if (any(plain%status/=qf_ok) .or. any(plain%price/=z%price)) error stop 'Extra unused curve pillar'

    t=actual_365_fixed(asof,quarter(4))
    call make_discount_curve(asof,[quarter(4)],[exp(-.06_dp*t)],flat_r,st)
    call make_discount_curve(asof,[quarter(4)],[exp(-.035_dp*t)],flat_y,st)
    call make_exercise_schedule(actual_365_fixed(asof,quarter(:3)),float_ex,st)
    plain=vg_bermudan_strip(rights,100._dp,k,t,.06_dp,.035_dp,model,float_ex)
    z=vg_bermudan_dated_strip(rights,100._dp,k,quarter(4),flat_r,flat_y,model,quarter(:3))
    if (any(plain%status/=qf_ok) .or. any(z%status/=qf_ok) .or. maxval(abs(z%price-plain%price))>2.e-11_dp) &
        error stop 'Flat vs dated interpolation'
    z=vg_bermudan_dated_strip(rights,100._dp,k,quarter(4),r,y,model)
    option0=variance_gamma_discount_strip(rights,100._dp,k,t,rf(4),yf(4),model)
    if (any(z%status/=qf_ok) .or. any(z%price/=option0%price) .or. any(z%grid_points/=0)) error stop 'Dated expiry only'
    plain=vg_bermudan_dated_strip(rights,100._dp,k,quarter(4),r,y,model,[integer::])
    if (any(plain%status/=qf_ok) .or. any(plain%price/=z%price)) error stop 'Explicit empty schedule'

    call make_discount_curve(asof,[mid],[exp(-.06_dp*actual_365_fixed(asof,mid))],short,st)
    call make_discount_curve(asof,[mid],[exp(-.06_dp*actual_365_fixed(asof,mid))],ext,st,extrapolate=.true.)
    a=vg_bermudan_dated_price(qf_put,100._dp,100._dp,quarter(4),short,flat_y,model,quarter(:3))
    if (a%status/=curve_beyond_last_pillar) error stop 'Missing coverage'
    a=vg_bermudan_dated_price(qf_put,100._dp,100._dp,quarter(4),ext,flat_y,model,quarter(:3))
    b=vg_bermudan_dated_price(qf_put,100._dp,100._dp,quarter(4),flat_r,flat_y,model,quarter(:3))
    if (a%status/=qf_ok .or. b%status/=qf_ok .or. abs(a%price-b%price)>2.e-11_dp) error stop 'Curve extrapolation'
    call make_discount_curve(asof+1,[end_day],[.97_dp],other,st)
    a=vg_bermudan_dated_price(qf_put,100._dp,100._dp,end_day,r,other,model,[mid])
    if (a%status/=curve_valuation_mismatch) error stop 'Curve valuation mismatch'
    a=vg_bermudan_dated_price(qf_put,100._dp,100._dp,asof-1,r,y,model)
    if (a%status/=curve_before_valuation) error stop 'Expiry before valuation'
    a=vg_bermudan_dated_price(qf_put,100._dp,110._dp,asof,r,y,model)
    if (a%status/=qf_expired .or. a%price/=10) error stop 'Same-day expiry'
    a=vg_bermudan_dated_price(qf_put,90._dp,140._dp,quarter(4),flat_r,flat_y,model,[asof,quarter(:3)])
    if (a%status/=qf_ok .or. a%price/=50) error stop 'Valuation-day exercise'
    a=vg_bermudan_dated_price(qf_put,90._dp,140._dp,quarter(4),r,y,model,[mid,mid])
    if (a%status/=qf_invalid) error stop 'Duplicate decision dates'
    a=vg_bermudan_dated_price(qf_put,90._dp,140._dp,quarter(4),r,y,model,[mid,asof])
    if (a%status/=qf_invalid) error stop 'Unsorted decision dates'
    a=vg_bermudan_dated_price(qf_put,90._dp,140._dp,quarter(4),r,y,model,[quarter(4)])
    if (a%status/=qf_invalid) error stop 'Explicit expiry in decision dates'
    a=vg_bermudan_dated_price(qf_put,90._dp,140._dp,quarter(4),r,y,model,[asof-1])
    if (a%status/=qf_invalid) error stop 'Decision before valuation'
end program test_vg_bermudan_dated
