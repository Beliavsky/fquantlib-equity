program test_vg_bermudan_cash
    use, intrinsic :: iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_dates, only: iso_day
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_price
    use qf_vg_bermudan, only: vg_bermudan_result,vg_bermudan_price,vg_bermudan_strip, &
        vg_bermudan_dated_price,vg_bermudan_dated_strip
    implicit none
    type(vg_parameters), parameter :: model=vg_parameters(.22_dp,.21_dp,-.28_dp)
    type(vg_bermudan_result) :: a,b,strip(4),flat(4)
    type(vg_result) :: exact,small
    type(cash_dividends) :: dividends
    type(exercise_schedule) :: mid,other,quarterly
    type(discount_curve) :: rate,divyield
    real(dp), parameter :: strikes(4)=[90._dp,100._dp,100._dp,110._dp]
    integer, parameter :: rights(4)=[qf_call,qf_call,qf_put,qf_put]
    real(dp), parameter :: r=.05_dp,q=.035_dp,h=91._dp/365
    type(vg_parameters), parameter :: down=vg_parameters(0._dp,.2_dp,-.3_dp),det=vg_parameters(0._dp,0._dp,0._dp)
    real(dp) :: k,cash,euro,berm,maxone,maxdated,rate_df(4),yield_df(4),coarse
    real(dp), parameter :: rr(4)=[.05_dp,.085_dp,-.015_dp,.08_dp],qq(4)=[.015_dp,.045_dp,.06_dp,.025_dp]
    integer :: i,status,side,pre,unit,ios,n,asof,days(4)
    character(160) :: header

    call make_exercise_schedule([.5_dp],mid,status)
    call make_exercise_schedule([.6_dp],other,status)
    maxone=0
    coarse=0
    n=0
    open(newunit=unit,file='fixtures/vg_cash_one.csv',status='old',action='read')
    read(unit,'(a)') header
    do
        read(unit,*,iostat=ios) side,k,cash,pre,euro,berm
        if (ios==iostat_end) exit
        if (ios/=0) error stop 'Cash one-date fixture malformed'
        call make_cash_dividends([.5_dp],[cash],dividends,status)
        if (status/=qf_ok) error stop 'Invalid one-date cash schedule'
        a=vg_bermudan_price(side,100._dp,k,1._dp,r,q,model,mid,half_points=880, &
            dividends=dividends,exercise_before_cash=pre==1)
        b=vg_bermudan_price(side,100._dp,k,1._dp,r,q,model,mid,half_points=128, &
            dividends=dividends,exercise_before_cash=pre==1)
        if (a%status/=qf_ok .or. b%status/=qf_ok) error stop 'Cash one-date status'
        if (a%price<a%european) error stop 'Early-exercise premium'
        maxone=max(maxone,abs(a%price-berm),abs(a%european-euro))
        coarse=max(coarse,abs(b%price-berm),abs(b%european-euro))
        if (n<4) print '(a,i3,i3,2f13.7)', 'ATM cash: side / before / European / Bermudan ',side,pre,a%european,a%price
        n=n+1
    end do
    close(unit)
    print '(a,2es13.4)', 'One-dividend error vs direct quadrature, coarse/fine: ',coarse,maxone
    if (n/=8 .or. maxone>2.e-3_dp .or. maxone>coarse/4) error stop 'One-date cash accuracy'

    asof=iso_day('2028-01-01')
    do i=1,4
        days(i)=asof+i*91
        rate_df(i)=exp(-h*sum(rr(:i)))
        yield_df(i)=exp(-h*sum(qq(:i)))
    end do
    call make_discount_curve(asof,days,rate_df,rate,status)
    call make_discount_curve(asof,days,yield_df,divyield,status)
    maxdated=0
    open(newunit=unit,file='fixtures/vg_cash_dated.csv',status='old',action='read')
    read(unit,'(a)') header
    do i=1,8
        read(unit,*) side,k,pre,euro,berm
        if (mod(i,2)==1) then
            flat=vg_bermudan_dated_strip(rights,100._dp,strikes,days(4),rate,divyield,model,days(:3), &
                half_points=880,cash_days=days([1,3]),cash_amounts=[6._dp,9._dp],exercise_before_cash=.false.)
            strip=vg_bermudan_dated_strip(rights,100._dp,strikes,days(4),rate,divyield,model,days(:3), &
                half_points=880,cash_days=days([1,3]),cash_amounts=[6._dp,9._dp],exercise_before_cash=.true.)
        end if
        n=(i+1)/2
        if (side/=rights(n) .or. k/=strikes(n)) error stop 'Wrong fixture order'
        a=merge(strip(n),flat(n),pre==1)
        if (a%status/=qf_ok .or. a%european/=flat(n)%european) error stop 'Dated cash status or Euro invariant'
        maxdated=max(maxdated,abs(a%price-berm),abs(a%european-euro))
    end do
    close(unit)
    print '(a,es13.4)', 'Two dated dividends: max error vs density convolution ',maxdated
    if (maxdated>2.e-3_dp) error stop 'Dated cash accuracy'
    b=vg_bermudan_dated_price(qf_put,100._dp,110._dp,days(4),rate,divyield,model,days(:3), &
        half_points=880,cash_days=days([1,3]),cash_amounts=[6._dp,9._dp])
    if (b%status/=qf_ok .or. abs(b%price-strip(4)%price)>2.e-12_dp) error stop 'Cash default or strip/scalar difference'
    b=vg_bermudan_dated_price(qf_put,100._dp,110._dp,days(4),rate,divyield,model,days(:3), &
        cash_days=days([1,3]))
    if (b%status/=qf_invalid) error stop 'Unpaired cash days and amounts'
    b=vg_bermudan_dated_price(qf_put,100._dp,110._dp,days(4),rate,divyield,model,days(:3), &
        cash_days=[asof],cash_amounts=[6._dp])
    if (b%status/=qf_invalid) error stop 'Cash at valuation'

    ! A terminal drop replaces a call strike K by K+D; a capped put is
    ! a put spread K+D minus D. Exercise before the drop ignores it.
    call make_cash_dividends([1._dp],[12._dp],dividends,status)
    a=vg_bermudan_price(qf_call,100._dp,100._dp,1._dp,r,q,model,dividends=dividends)
    if (a%status/=qf_invalid) error stop 'Ambiguous cash at expiry'
    a=vg_bermudan_price(qf_call,100._dp,100._dp,1._dp,r,q,model,dividends=dividends,expiry_before_cash=.true.)
    b=vg_bermudan_price(qf_call,100._dp,100._dp,1._dp,r,q,model)
    if (a%status/=qf_ok .or. a%price/=b%price .or. a%grid_points/=0) error stop 'Expiry before drop'
    a=vg_bermudan_price(qf_call,100._dp,100._dp,1._dp,r,q,model,half_points=880, &
        dividends=dividends,expiry_before_cash=.false.)
    exact=variance_gamma_price(qf_call,100._dp,112._dp,1._dp,r,q,model)
    if (a%status/=qf_ok .or. abs(a%price-exact%price)>2.e-3_dp .or. a%premium/=0) error stop 'Expiry after drop call'
    a=vg_bermudan_price(qf_put,100._dp,100._dp,1._dp,r,q,model,half_points=880, &
        dividends=dividends,expiry_before_cash=.false.)
    exact=variance_gamma_price(qf_put,100._dp,112._dp,1._dp,r,q,model)
    small=variance_gamma_price(qf_put,100._dp,12._dp,1._dp,r,q,model)
    if (a%status/=qf_ok .or. abs(a%price-exact%price+small%price)>2.e-3_dp) error stop 'Expiry after drop put spread'

    call make_cash_dividends([.25_dp],[50._dp],dividends,status)
    a=vg_bermudan_price(qf_put,35._dp,45._dp,1._dp,r,q,down,other,half_points=512,dividends=dividends)
    if (a%status/=qf_ok .or. abs(a%price-45*exp(-r*.6_dp))>1.e-8_dp .or. &
        abs(a%european-45*exp(-r))>1.e-8_dp) error stop 'Absorb at zero, wait until first decision'
    b=vg_bermudan_price(qf_put,35._dp,45._dp,1._dp,-r,q,down,other,half_points=512,dividends=dividends)
    if (b%status/=qf_ok .or. abs(b%price-45*exp(r))>1.e-8_dp) error stop 'Absorb at zero, negative rates favor expiry'
    b=vg_bermudan_price(qf_put,35._dp,45._dp,1._dp,r,q,det,other,dividends=dividends)
    if (b%status/=qf_ok .or. b%grid_points/=0 .or. abs(a%price-b%price)>1.e-8_dp) error stop 'Deterministic cash path'

    call make_exercise_schedule([h,2*h,3*h],quarterly,status)
    call make_cash_dividends([h,3*h],[0._dp,0._dp],dividends,status)
    flat=vg_bermudan_strip(rights,100._dp,strikes,4*h,r,q,model,quarterly)
    strip=vg_bermudan_strip(rights,100._dp,strikes,4*h,r,q,model,quarterly,dividends=dividends)
    if (any(strip%status/=qf_ok) .or. any(strip%price/=flat%price)) error stop 'Zero-cash fast path'
    b=vg_bermudan_dated_price(qf_put,100._dp,100._dp,days(4),rate,divyield,model,days(:3), &
        cash_days=days([1,1]),cash_amounts=[5._dp,6._dp])
    if (b%status/=qf_invalid) error stop 'Duplicate cash dates'
end program test_vg_bermudan_cash
