! Compare dated FD with dated MC on the same calendar, curves and cash.
program verify_heston_hw_dated
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_dates, only: iso_day
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan_dated_strip,hybrid_hw_bermudan_result
    implicit none
    integer, parameter :: side(2)=[qf_call,qf_put]
    real(dp), parameter :: k(2)=[92._dp,106._dp]
    type(discount_curve) :: rf,dq
    type(hybrid_hw_model) :: model
    type(hybrid_hw_bermudan_result) :: mc(2)
    type(heston_hw_fd_result) :: fd
    integer :: day,expiry,j,c,st
    logical :: before
    real(dp) :: gap
    day=iso_day('2026-12-08')
    expiry=day+730
    call make_discount_curve(day,day+[183,310,730],exp(-[.014_dp,.03_dp,.074_dp]),rf,st)
    if (st/=qf_ok) error stop 'dated rates'
    call make_discount_curve(day,day+[120,250,730],exp(-[.018_dp,.022_dp,.07_dp]),dq,st)
    if (st/=qf_ok) error stop 'dated yield'
    model=hybrid_hw_model(heston_parameters(.04_dp,1.2_dp,.047_dp,.36_dp,-.5_dp), &
        heston_hw_rate_parameters(.15_dp,.035_dp),0._dp,0._dp,-.42_dp,2._dp)
    print '(a)', 'exercise_before_cash,side,strike,fd,mc,mc_se,absolute_gap'
    do c=1,2
        before=c==1
        mc=hybrid_hw_bermudan_dated_strip(side,100._dp,k,model,expiry,rf,dq,[day+183,day+365], &
              40000,110000,96,1943,[day+183,day+490],[9._dp,6._dp],exercise_before_cash=before)
        if (any(mc%status/=qf_ok)) error stop 'dated MC'
        do j=1,2
            fd=heston_hw_fd_dated_price(side(j),100._dp,k(j),expiry,rf,dq,model%equity, &
                model%rates,model%stock_rate_correlation,177,43,27,144,exercise_days=[day+183,day+365], &
                cash_days=[day+183,day+490],cash_amounts=[9._dp,6._dp],exercise_before_cash=before)
            if (fd%status/=qf_ok.or.fd%cash_events/=2.or.fd%exercise_steps/=2) error stop 'dated FD'
            gap=abs(fd%price-mc(j)%price)
            print '(l1,a,i0,5(a,f15.8))',before,',',side(j),',',k(j),',',fd%price,',',mc(j)%price, &
                ',',mc(j)%standard_error,',',gap
            if (gap>3*mc(j)%standard_error+.025_dp) error stop 'dated FD–MC agreement'
        end do
    end do
end program
