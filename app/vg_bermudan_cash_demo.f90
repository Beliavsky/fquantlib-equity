program vg_bermudan_cash_demo
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_dates, only: iso_day
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_variance_gamma, only: vg_parameters
    use qf_vg_bermudan, only: vg_bermudan_result,vg_bermudan_dated_strip
    implicit none
    integer :: asof,exdate,expiry,st,i
    type(discount_curve) :: rates,yields
    type(vg_bermudan_result) :: pre(2),post(2)
    type(vg_parameters), parameter :: model=vg_parameters(.22_dp,.21_dp,-.28_dp)
    integer, parameter :: side(2)=[qf_call,qf_put]
    real(dp), parameter :: k(2)=[100._dp,100._dp]
    character(4), parameter :: label(2)=['Call','Put ']
    asof=iso_day('2028-01-01')
    exdate=iso_day('2028-07-01')
    expiry=iso_day('2028-12-31')
    call make_discount_curve(asof,[expiry],[exp(-.05_dp)],rates,st)
    if (st/=qf_ok) error stop 'Invalid rate curve'
    call make_discount_curve(asof,[expiry],[exp(-.035_dp)],yields,st)
    if (st/=qf_ok) error stop 'Invalid yield curve'
    pre=vg_bermudan_dated_strip(side,100._dp,k,expiry,rates,yields,model,[exdate],half_points=880, &
        cash_days=[exdate],cash_amounts=[12._dp],exercise_before_cash=.true.)
    post=vg_bermudan_dated_strip(side,100._dp,k,expiry,rates,yields,model,[exdate],half_points=880, &
        cash_days=[exdate],cash_amounts=[12._dp],exercise_before_cash=.false.)
    if (any(pre%status/=qf_ok) .or. any(post%status/=qf_ok)) error stop 'Cash VG rollback failed'
    print '(a)', 'Side          European  Before-drop exercise   After-drop exercise'
    do i=1,2
        print '(a4,f18.6,2f22.6)',label(i),pre(i)%european,pre(i)%price,post(i)%price
    end do
end program vg_bermudan_cash_demo
