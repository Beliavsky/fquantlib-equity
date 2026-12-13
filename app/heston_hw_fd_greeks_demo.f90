program heston_hw_fd_greeks_demo
    use qf_equity, only: dp,qf_ok,qf_call
    use qf_dates, only: iso_day
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_hw_fd
    implicit none
    type(discount_curve) :: carry,yield
    type(heston_parameters) :: model
    type(heston_hw_rate_parameters) :: hw
    type(heston_hw_fd_result) :: pre(3),post(3)
    integer :: now,ex,expiry,st,i
    real(dp), parameter :: strikes(*)=[95._dp,100._dp,105._dp]
    now=iso_day('2026-07-02')
    ex=now+1
    expiry=now+45
    call make_discount_curve(now,[expiry],exp(-[.04_dp*45/365]),carry,st)
    if (st/=qf_ok) error stop 'discount curve'
    call make_discount_curve(now,[expiry],exp(-[.01_dp*45/365]),yield,st)
    if (st/=qf_ok) error stop 'yield curve'
    model=heston_parameters(.04_dp,1.1_dp,.045_dp,.38_dp,-.52_dp)
    hw=heston_hw_rate_parameters(.15_dp,.025_dp)
    call heston_hw_fd_dated_strip(qf_call,100._dp,strikes,expiry,carry,yield,model,hw,.35_dp,pre, &
        exercise_days=[ex],cash_days=[ex],cash_amounts=[12._dp],exercise_before_cash=.true.,greeks=.true.)
    call heston_hw_fd_dated_strip(qf_call,100._dp,strikes,expiry,carry,yield,model,hw,.35_dp,post, &
        exercise_days=[ex],cash_days=[ex],cash_amounts=[12._dp],greeks=.true.)
    if (any(pre%greeks_status/=qf_ok).or.any(post%greeks_status/=qf_ok)) error stop 'Greeks unavailable'
    print '(a)', 'Bermudan calls: one decision tomorrow, coincident with $12 cash drop.'
    print '(a)', 'Vega is per one volatility point; gamma uses a symmetric 1% spot bump.'
    print '(a)', 'Strike  Exercise vs cash     Price      Delta      Gamma       Vega'
    do i=1,size(strikes)
        call row(strikes(i),'before',pre(i))
        call row(strikes(i),'after ',post(i))
    end do
contains
    subroutine row(strike,label,r)
        real(dp), intent(in) :: strike
        character(*), intent(in) :: label
        type(heston_hw_fd_result), intent(in) :: r
        print '(f6.1,6x,a,6x,4f11.6)',strike,label,r%price,r%delta,r%gamma,.01_dp*r%initial_vol_vega
    end subroutine
end program
