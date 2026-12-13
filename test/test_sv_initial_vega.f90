program test_sv_initial_vega
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,bsm_price_greeks,bsm_result
    use qf_heston, only: heston_parameters,heston_result,heston_price
    use qf_bates, only: bates_price,bates_jumps
    use qf_heston_fd, only: heston_fd_result,heston_fd_price,heston_fd_price_strip, &
                            sv_greeks_ok,sv_greeks_unavailable,sv_greeks_exercise_boundary
    use qf_bates_fd, only: bates_fd_price,bates_fd_price_strip
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(heston_parameters), parameter :: stochastic=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.5_dp)
    type(heston_parameters), parameter :: absorbed=heston_parameters(0._dp,1._dp,0._dp,0._dp,-.5_dp)
    type(bates_jumps), parameter :: jumps=bates_jumps(.55_dp,-.12_dp,.23_dp),none=bates_jumps(0._dp,0._dp,0._dp)
    real(dp), parameter :: t=.5_dp, r=.04_dp, q=.01_dp, s=100._dp, h=.0005_dp
    real(dp), parameter :: strikes(*)=[89.4_dp,100._dp,110.3_dp]
    type(heston_fd_result) :: g,a,b,strip(size(strikes)),zero_jump(size(strikes))
    type(heston_result) :: lo,hi
    type(heston_parameters) :: p,down,up
    type(cash_dividends) :: cash
    type(exercise_schedule) :: decision
    type(bsm_result) :: black
    real(dp) :: eff,avg_weight,ref,max_heston,max_bates,max_cash
    integer :: i,stat

    ! Independent analytic result when variance mean reverts deterministically.
    p=heston_parameters(.063_dp,2.1_dp,.03_dp,0._dp,-.4_dp)
    avg_weight=(1-exp(-p%kappa*t))/(p%kappa*t)
    eff=sqrt(p%theta+(p%v0-p%theta)*avg_weight)
    black=bsm_price_greeks(qf_call,97.2_dp,100._dp,t,r,q,eff)
    ref=.01_dp*black%vega*avg_weight*sqrt(p%v0)/eff
    g=heston_fd_price(qf_call,97.2_dp,100._dp,t,r,q,p,spot_steps=256,variance_steps=96,time_steps=240)
    call agree(g,ref,.00065_dp)

    ! Change v0 only, not theta or sigma (the volatility of variance).
    call bump(stochastic,down,up)
    call heston_fd_price_strip(qf_put,s,strikes,t,r,q,stochastic,strip,spot_steps=256,variance_steps=96,time_steps=240)
    call bates_fd_price_strip(qf_put,s,strikes,t,r,q,stochastic,none,zero_jump, &
                              spot_steps=256,variance_steps=96,time_steps=240)
    if (any(strip%initial_vega/=zero_jump%initial_vega)) error stop 'Zero-jump initial vega mismatch'
    max_heston=0
    do i=1,size(strikes)
        lo=heston_price(qf_put,s,strikes(i),t,r,q,down)
        hi=heston_price(qf_put,s,strikes(i),t,r,q,up)
        if (lo%status/=qf_ok .or. hi%status/=qf_ok) error stop 'Heston Fourier bump'
        ref=.01_dp*(hi%price-lo%price)/(2*h)
        call agree(strip(i),ref,.0012_dp)
        max_heston=max(max_heston,abs(strip(i)%initial_vega-ref))
    end do
    call bates_fd_price_strip(qf_call,s,strikes,t,r,q,stochastic,jumps,strip, &
                              spot_steps=256,variance_steps=96,time_steps=240,jump_order=32)
    max_bates=0
    do i=1,size(strikes)
        lo=bates_price(qf_call,s,strikes(i),t,r,q,down,jumps)
        hi=bates_price(qf_call,s,strikes(i),t,r,q,up,jumps)
        if (lo%status/=qf_ok .or. hi%status/=qf_ok) error stop 'Bates Fourier bump'
        ref=.01_dp*(hi%price-lo%price)/(2*h)
        call agree(strip(i),ref,.0014_dp)
        max_bates=max(max_bates,abs(strip(i)%initial_vega-ref))
    end do

    ! Nonzero cash uses the valuation-spot normalization in the strip.
    ! A separate fine bumped solve checks that rescaling, for both models.
    call make_cash_dividends([.20_dp],[6._dp],cash,stat)
    if (stat/=qf_ok) error stop 'Cash setup'
    call make_exercise_schedule([.20_dp,.32_dp],decision,stat)
    if (stat/=qf_ok) error stop 'Exercise schedule'
    call heston_fd_price_strip(qf_call,96._dp,strikes,t,r,q,stochastic,strip,.true.,288,96,270,dividends=cash)
    a=heston_fd_price(qf_call,96._dp,strikes(2),t,r,q,down,.true.,352,120,360,dividends=cash)
    b=heston_fd_price(qf_call,96._dp,strikes(2),t,r,q,up,.true.,352,120,360,dividends=cash)
    if (a%status/=qf_ok .or. b%status/=qf_ok) error stop 'American bumps'
    ref=.01_dp*(b%price-a%price)/(2*h)
    call agree(strip(2),ref,.002_dp)
    max_cash=abs(strip(2)%initial_vega-ref)
    call bates_fd_price_strip(qf_put,103._dp,strikes,t,r,q,stochastic,jumps,strip, &
              spot_steps=256,variance_steps=96,time_steps=260,jump_order=16,dividends=cash,exercise=decision)
    a=bates_fd_price(qf_put,103._dp,strikes(2),t,r,q,down,jumps,spot_steps=352,variance_steps=120,time_steps=360, &
                       jump_order=16,dividends=cash,exercise=decision)
    b=bates_fd_price(qf_put,103._dp,strikes(2),t,r,q,up,jumps,spot_steps=352,variance_steps=120,time_steps=360, &
                       jump_order=16,dividends=cash,exercise=decision)
    if (a%status/=qf_ok .or. b%status/=qf_ok) error stop 'Bates cash bumps'
    ref=.01_dp*(b%price-a%price)/(2*h)
    call agree(strip(2),ref,.002_dp)
    max_cash=max(max_cash,abs(strip(2)%initial_vega-ref))

    ! Zero on a positive exercise plateau and at expiry, not at an
    ! exercise-transition stencil or an absorbing zero-variance shortcut.
    g=heston_fd_price(qf_put,80._dp,100._dp,t,.07_dp,q,constant,.true.,128,40,140)
    call agree(g,0._dp,0._dp)
    g=heston_fd_price(qf_put,85._dp,100._dp,t,.07_dp,q,constant,.true.,128,40,140)
    if (g%status/=qf_ok .or. g%initial_vega_status/=sv_greeks_exercise_boundary .or. &
        .not. ieee_is_nan(g%initial_vega)) error stop 'Exercise boundary vega'
    g=heston_fd_price(qf_call,s,s,0._dp,r,q,constant)
    if (g%status/=qf_expired .or. g%initial_vega_status/=sv_greeks_ok .or. g%initial_vega/=0) error stop 'Expiry vega'
    g=heston_fd_price(qf_call,s,s,t,r,q,absorbed)
    if (g%status/=qf_ok .or. g%initial_vega_status/=sv_greeks_unavailable .or. .not. ieee_is_nan(g%initial_vega)) &
        error stop 'Absorbing vega'
    p=stochastic
    p%v0=0
    g=heston_fd_price(qf_call,s,s,t,r,q,p)
    if (g%status/=qf_ok .or. g%initial_vega_status/=sv_greeks_unavailable .or. .not. ieee_is_nan(g%initial_vega)) &
        error stop 'Zero variance boundary vega'
    g=heston_fd_price(qf_call,s,s,t,r,q,constant,spot_steps=10)
    if (g%status/=qf_invalid .or. g%initial_vega_status/=sv_greeks_unavailable .or. .not. ieee_is_nan(g%initial_vega)) &
        error stop 'Invalid result vega'
    print '(a,3(1x,es12.5))','Max absolute initial-vega error per point: Heston, Bates, cash',max_heston,max_bates,max_cash
contains
    pure subroutine bump(params,d,u)
        type(heston_parameters), intent(in) :: params
        type(heston_parameters), intent(out) :: d,u
        d=params
        u=params
        d%v0=(sqrt(params%v0)-h)**2
        u%v0=(sqrt(params%v0)+h)**2
    end subroutine bump

    subroutine agree(g,ref,tol)
        type(heston_fd_result), intent(in) :: g
        real(dp), intent(in) :: ref,tol
        if (g%status/=qf_ok .or. g%initial_vega_status/=sv_greeks_ok) error stop 'Initial vega not available'
        if (.not. ieee_is_finite(g%initial_vega)) error stop 'Nonfinite initial vega'
        if (abs(g%initial_vega-ref)>tol) then
            print *, 'Initial vega / reference / tolerance:',g%initial_vega,ref,tol
            error stop 'Initial vega disagreement'
        end if
    end subroutine agree
end program test_sv_initial_vega
