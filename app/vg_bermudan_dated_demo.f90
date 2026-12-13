program vg_bermudan_dated_demo
    use qf_equity, only: dp,qf_put,qf_ok
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_variance_gamma, only: vg_parameters
    use qf_vg_bermudan, only: vg_bermudan_result,vg_bermudan_dated_price
    implicit none
    integer :: asof,decision,expiry,status,i
    real(dp) :: u,t
    real(dp), parameter :: front_rates(3)=[.06_dp,.11_dp,.01_dp],front_yields(3)=[.035_dp,.055_dp,.01_dp]
    character(12), parameter :: label(3)=['Flat        ','Front-loaded','Back-loaded ']
    type(discount_curve) :: rates,yields
    type(vg_bermudan_result) :: put
    type(vg_parameters), parameter :: model=vg_parameters(.22_dp,.21_dp,-.28_dp)
    asof=iso_day('2028-01-01')
    decision=iso_day('2028-07-01')
    expiry=iso_day('2028-12-31')
    u=actual_365_fixed(asof,decision)
    t=actual_365_fixed(asof,expiry)
    print '(a)', 'Curve shape         European      Bermudan       Premium'
    do i=1,3
        call make_discount_curve(asof,[decision,expiry],exp(-[front_rates(i)*u,.06_dp*t]),rates,status)
        if (status/=qf_ok) error stop 'Invalid rate curve'
        call make_discount_curve(asof,[decision,expiry],exp(-[front_yields(i)*u,.035_dp*t]),yields,status)
        if (status/=qf_ok) error stop 'Invalid yield curve'
        put=vg_bermudan_dated_price(qf_put,100._dp,100._dp,expiry,rates,yields,model,[decision],half_points=768)
        if (put%status/=qf_ok) error stop 'Dated VG rollback failed'
        print '(a12,3f14.6)',label(i),put%european,put%price,put%premium
    end do
end program vg_bermudan_dated_demo
