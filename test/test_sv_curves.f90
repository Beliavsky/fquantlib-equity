program test_sv_curves
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,forward_path,make_discount_curve,discount_forward_path
    use qf_heston, only: heston_parameters,heston_result,heston_price
    use qf_heston_fd, only: heston_fd_result,heston_fd_price
    use qf_bates, only: bates_price
    use qf_bates_fd, only: bates_jumps,bates_fd_price
    use qf_fd, only: fd_result,finite_difference_price
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_variance_clock, only: variance_path
    implicit none
    type(heston_parameters), parameter :: model=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.5_dp)
    type(heston_parameters), parameter :: zero=heston_parameters(0._dp,1._dp,0._dp,.48_dp,-.65_dp)
    type(bates_jumps), parameter :: jumps=bates_jumps(.40_dp,-.13_dp,.19_dp)
    real(dp), parameter :: r=.04_dp,q=.01_dp,early_r=-.12_dp,early_q=.10_dp
    type(discount_curve) :: r_curve,q_curve
    type(forward_path) :: rp,qp,rf,qf,bad
    type(cash_dividends) :: cash
    type(exercise_schedule) :: dates
    type(variance_path) :: clock
    type(heston_fd_result) :: a,b,h_early,h_flat,b_early,b_flat
    type(heston_result) :: he
    type(fd_result) :: one
    integer :: days(2),asof,status,side
    real(dp) :: t,t1,reference,sg,expected,integrated_variance

    asof=iso_day('2024-01-01')
    days=[iso_day('2024-07-01'),iso_day('2024-12-30')]
    t1=actual_365_fixed(asof,days(1))
    t=actual_365_fixed(asof,days(2))
    if (t1 /= t/2) error stop 'Bad fixture dates'
    call make_discount_curve(asof,days,exp(-[early_r*t1,r*t]),r_curve,status)
    if (status /= qf_ok) error stop 'Rate curve'
    call make_discount_curve(asof,days,exp(-[early_q*t1,q*t]),q_curve,status)
    if (status /= qf_ok) error stop 'Yield curve'
    call discount_forward_path(r_curve,days(2),rp,status)
    if (status /= qf_ok) error stop 'Rate path'
    call discount_forward_path(q_curve,days(2),qp,status)
    if (status /= qf_ok) error stop 'Yield path'
    if (size(rp%rates) /= 2 .or. size(qp%rates) /= 2) error stop 'Term curve flattened'
    rf=forward_path([t1,t],[r,r])
    qf=forward_path([t],[q])

    ! Bitwise checks with and without fixed cash and scheduled exercise,
    ! including changing the positional placeholders for the flat paths.
    call make_cash_dividends([t1],[6._dp],cash,status)
    if (status /= qf_ok) error stop 'Cash'
    call make_exercise_schedule([0._dp,t1],dates,status)
    if (status /= qf_ok) error stop 'Exercise'
    a=heston_fd_price(qf_call,100._dp,97._dp,t,r,q,model,.true.,128,44,120)
    b=heston_fd_price(qf_call,100._dp,97._dp,t,0._dp,0._dp,model,.true.,128,44,120,rate_path=rf,yield_path=qf)
    call same(a,b)
    a=bates_fd_price(qf_put,100._dp,97._dp,t,r,q,model,jumps,spot_steps=128,variance_steps=44,time_steps=120, &
                     dividends=cash,exercise=dates,exercise_before_cash=.true.)
    b=bates_fd_price(qf_put,100._dp,97._dp,t,0._dp,0._dp,model,jumps,spot_steps=128,variance_steps=44,time_steps=120, &
                     dividends=cash,exercise=dates,exercise_before_cash=.true.,rate_path=rf,yield_path=qf)
    call same(a,b)

    ! Fourier oracle with identical terminal discounts, regardless of
    ! their timing. Check each path both together and separately.
    do side=qf_put,qf_call,2
        a=heston_fd_price(side,100._dp,100._dp,t,0._dp,0._dp,model,.false.,224,72,220,rate_path=rp,yield_path=qp)
        he=heston_price(side,100._dp,100._dp,t,r,q,model)
        if (he%status /= qf_ok) error stop 'Heston analytic'
        call price_near(a,he%price,.012_dp)
        b=bates_fd_price(side,100._dp,100._dp,t,r,0._dp,model,jumps,.false.,192,64,180,yield_path=qp)
        he=bates_price(side,100._dp,100._dp,t,r,q,model,jumps)
        if (he%status /= qf_ok) error stop 'Bates analytic'
        call price_near(b,he%price,.018_dp)
    end do

    h_early=heston_fd_price(qf_put,90._dp,100._dp,t,r,q,model,.true.,160,56,160,rate_path=rp,yield_path=qp)
    h_flat=heston_fd_price(qf_put,90._dp,100._dp,t,r,q,model,.true.,160,56,160)
    b_early=bates_fd_price(qf_put,90._dp,100._dp,t,r,q,model,jumps,.true.,128,44,140,rate_path=rp,yield_path=qp)
    b_flat=bates_fd_price(qf_put,90._dp,100._dp,t,r,q,model,jumps,.true.,128,44,140)
    if (any([h_early%status,h_flat%status,b_early%status,b_flat%status] /= qf_ok)) error stop 'Timing price'
    if (min(h_early%price-h_flat%price,b_early%price-b_flat%price) < 2) error stop 'Lost exercise timing'

    ! The deterministic shortcut is exact: at the midyear rate/yield
    ! reversal (and before cash if scheduled that way), exercise wins.
    a=heston_fd_price(qf_put,80._dp,100._dp,t,r,q,zero,.true.,rate_path=rp,yield_path=qp)
    expected=100*exp(-early_r*t1)-80*exp(-early_q*t1)
    call price_near(a,expected,2.e-12_dp)
    if (a%time_steps /= 0) error stop 'Lost deterministic shortcut'
    a=heston_fd_price(qf_put,80._dp,100._dp,t,r,q,zero,dividends=cash,exercise=dates, &
                      exercise_before_cash=.true.,rate_path=rp,yield_path=qp)
    call price_near(a,expected,2.e-12_dp)
    b=heston_fd_price(qf_put,80._dp,100._dp,t,r,q,zero,dividends=cash,exercise=dates,rate_path=rp,yield_path=qp)
    call price_near(b,expected+6*exp(-early_r*t1),2.e-12_dp)

    ! Common knots (rate, yield, cash, exercise, diffusion clock) in the
    ! constant-variance limit match the independent 1D time stepper.
    clock%ends=[t1,t]
    clock%weights=[.50_dp,1.5_dp]
    a=heston_fd_price(qf_put,99._dp,100._dp,t,r,q,constant,spot_steps=256,variance_steps=68,time_steps=320, &
                      dividends=cash,exercise=dates,variance_clock=clock,rate_path=rp,yield_path=qp)
    one=finite_difference_price(qf_put,99._dp,100._dp,t,r,q,.2_dp,768,1100,concentrated=.true., &
                                dividends=cash,exercise=dates,variance_clock=clock,rate_path=rp,yield_path=qp)
    if (one%status /= qf_ok) error stop '1D dated reference'
    call price_near(a,one%price,.014_dp)
    if (.not. all(ieee_is_finite([a%delta,a%gamma]))) error stop 'Curve Greeks missing'
    if (abs(a%delta-one%delta)>.004_dp .or. abs(a%gamma-one%gamma)>.003_dp) error stop 'Curve Greeks mismatch'

    ! Calendar carry and diffusion clocks are independent; a transformed
    ! Black reference uses the time integral of variance at unchanged carry.
    b=heston_fd_price(qf_call,99._dp,100._dp,t,r,q,constant,.false.,224,64,240, &
                      variance_clock=clock,rate_path=rp,yield_path=qp)
    integrated_variance=.04_dp*sum(clock%weights*[t1,t-t1])
    sg=sqrt(integrated_variance/t)
    one=finite_difference_price(qf_call,99._dp,100._dp,t,r,q,sg,768,1100,.false.)
    call price_near(b,one%price,.012_dp)
    reference=b%price

    bad=forward_path([t1],[r])
    a=heston_fd_price(qf_call,100._dp,100._dp,t,r,q,model,rate_path=bad)
    if (a%status /= qf_invalid) error stop 'Truncated curve accepted'
    bad=forward_path([t1,t],[q,.75_dp])
    b=bates_fd_price(qf_call,100._dp,100._dp,t,r,q,model,jumps,yield_path=bad)
    if (b%status /= qf_invalid) error stop 'Rate outside supported range accepted'
    print '(a,4(f11.6,1x))','American flat / dated Heston and Bates: ',h_flat%price,h_early%price,b_flat%price,b_early%price
    print '(a,2(f11.6,1x))','Clock adjusted European FD / constant-volatility reference: ',reference,one%price
contains
    subroutine same(a,b)
        type(heston_fd_result), intent(in) :: a,b
        if (min(a%status,b%status) /= qf_ok .or. a%status /= b%status) error stop 'Flat curve pricing'
        if (any([a%price,a%delta,a%gamma,a%spot_min,a%spot_max,a%variance_max] /= &
                [b%price,b%delta,b%gamma,b%spot_min,b%spot_max,b%variance_max])) error stop 'Flat path is not bitwise identical'
        if (a%greeks_status /= b%greeks_status .or. a%time_steps /= b%time_steps) error stop 'Flat path changed solver'
    end subroutine same

    subroutine price_near(a,value,tol)
        type(heston_fd_result), intent(in) :: a
        real(dp), intent(in) :: value,tol
        if (a%status /= qf_ok) error stop 'No curve price'
        if (abs(a%price-value)>tol) then
            print *, 'Got ',a%price,' expected ',value
            error stop 'Curve price mismatch'
        end if
    end subroutine price_near
end program test_sv_curves
