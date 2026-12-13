program test_sv_greeks
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_is_finite
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,bsm_result,bsm_price_greeks
    use qf_fd, only: fd_result,finite_difference_price
    use qf_heston, only: heston_parameters
    use qf_heston_fd, only: heston_fd_result,heston_fd_price
    use qf_bates_fd, only: bates_jumps,bates_fd_price,sv_greeks_ok,sv_greeks_exercise_boundary,sv_greeks_unavailable
    implicit none
    type(heston_parameters), parameter :: constant=heston_parameters(.04_dp,1._dp,.04_dp,0._dp,-.5_dp)
    type(heston_parameters), parameter :: stochastic=heston_parameters(.04_dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: absorbed=heston_parameters(0._dp,0._dp,.04_dp,.48_dp,-.65_dp)
    type(heston_parameters), parameter :: starts_at_zero=heston_parameters(0._dp,1.6_dp,.045_dp,.48_dp,-.65_dp)
    type(bates_jumps), parameter :: no_jumps=bates_jumps(0._dp,-.1_dp,.2_dp), jumps=bates_jumps(.6_dp,-.1_dp,.2_dp)
    real(dp), parameter :: k=100._dp,t=.5_dp,r=.07_dp,q=.01_dp
    type(heston_fd_result) :: out,base,put,near_result,deep
    type(heston_fd_result) :: strip(2)
    type(bsm_result) :: bsm
    type(fd_result) :: fd

    ! Test both sides of ATM, away from a grid knot, and exercise elemental use.
    strip=heston_fd_price([qf_call,qf_put],[97.25_dp,101.4_dp],k,t,r,q,constant,spot_steps=192)
    bsm=bsm_price_greeks(qf_call,97.25_dp,k,t,r,q,.2_dp)
    call agree(strip(1),bsm%delta,bsm%gamma,.0005_dp,.0003_dp)
    bsm=bsm_price_greeks(qf_put,101.4_dp,k,t,r,q,.2_dp)
    call agree(strip(2),bsm%delta,bsm%gamma,.0005_dp,.0003_dp)

    base=heston_fd_price(qf_call,98.31_dp,k,t,r,q,stochastic,spot_steps=192)
    out=bates_fd_price(qf_call,98.31_dp,k,t,r,q,stochastic,no_jumps,spot_steps=192)
    if (any([out%price,out%delta,out%gamma] /= [base%price,base%delta,base%gamma])) error stop 'Zero-jump Greeks'
    put=bates_fd_price(qf_put,98.31_dp,k,t,r,q,stochastic,jumps,spot_steps=128,variance_steps=48,time_steps=160)
    out=bates_fd_price(qf_call,98.31_dp,k,t,r,q,stochastic,jumps,spot_steps=128,variance_steps=48,time_steps=160)
    call agree(out,put%delta+exp(-q*t),put%gamma,.00015_dp,.00015_dp)
    if (put%greeks_status /= sv_greeks_ok) error stop 'Put Greeks missing'
    out=heston_fd_price(qf_call,102.1_dp,k,t,r,q,starts_at_zero,spot_steps=192)
    if (out%greeks_status /= sv_greeks_ok .or. out%delta < 0 .or. out%gamma <= 0) error stop 'Zero variance edge'

    ! Exact exercise slope on the plateau; critical curve crosses the
    ! stencil at spot 85, and does not contaminate smooth continuation at 92.
    deep=heston_fd_price(qf_put,82._dp,k,t,r,q,constant,.true.,128,40,140)
    call agree(deep,-1._dp,0._dp,0._dp,0._dp)
    near_result=heston_fd_price(qf_put,85._dp,k,t,r,q,constant,.true.,128,40,140)
    if (near_result%status /= qf_ok .or. near_result%greeks_status /= sv_greeks_exercise_boundary) &
        error stop 'Unflagged exercise boundary'
    if (.not. all(ieee_is_finite([near_result%delta,near_result%gamma]))) error stop 'Boundary estimate missing'
    out=heston_fd_price(qf_put,92._dp,k,t,r,q,constant,.true.,256,72,320)
    fd=finite_difference_price(qf_put,92._dp,k,t,r,q,.2_dp,640,1024,.true.,concentrated=.true.)
    if (fd%status /= qf_ok) error stop '1D reference failed'
    call agree(out,fd%delta,fd%gamma,.001_dp,.001_dp)
    out=bates_fd_price(qf_put,65._dp,k,t,r,q,stochastic,jumps,.true.,128,48,160)
    call agree(out,-1._dp,0._dp,0._dp,0._dp)

    out=heston_fd_price(qf_put,90._dp,k,0._dp,r,q,constant)
    if (out%status /= qf_expired .or. out%greeks_status /= sv_greeks_ok .or. &
        out%delta /= -1 .or. out%gamma /= 0) error stop 'Expiry ITM'
    out=heston_fd_price(qf_put,110._dp,k,0._dp,r,q,constant)
    if (out%status /= qf_expired .or. out%greeks_status /= sv_greeks_ok .or. &
        out%delta /= 0 .or. out%gamma /= 0) error stop 'Expiry OTM'
    out=heston_fd_price(qf_put,k,k,0._dp,r,q,constant)
    if (out%status /= qf_expired) error stop 'Expiry at-the-money'
    call unavailable(out)
    out=heston_fd_price(qf_put,k,k,t,r,q,constant,spot_steps=21)
    if (out%status /= qf_invalid) error stop 'Invalid grid accepted'
    call unavailable(out)
    out=heston_fd_price(qf_call,k,k,t,r,q,absorbed,.true.)
    if (out%status /= qf_ok .or. out%time_steps /= 0) error stop 'Deterministic price unavailable'
    call unavailable(out)
    print '(a)', 'Heston/Bates Greeks: BSM, 1D American FD, parity, expiry, exercise plateau and boundary pass'
contains
    subroutine agree(g,delta,gamma,dtol,gtol)
        type(heston_fd_result), intent(in) :: g
        real(dp), intent(in) :: delta,gamma,dtol,gtol
        if (g%status /= qf_ok .or. g%greeks_status /= sv_greeks_ok) error stop 'Grid Greeks missing'
        if (.not. all(ieee_is_finite([g%delta,g%gamma]))) error stop 'Nonfinite Greeks'
        if (abs(g%delta-delta)>dtol .or. abs(g%gamma-gamma)>gtol) then
            print *, 'Got:',g%delta,g%gamma,' expected:',delta,gamma
            error stop 'Greeks comparison'
        end if
    end subroutine agree

    subroutine unavailable(g)
        type(heston_fd_result), intent(in) :: g
        if (g%greeks_status /= sv_greeks_unavailable .or. .not. all(ieee_is_nan([g%delta,g%gamma]))) &
            error stop 'Unexpected Greeks'
    end subroutine unavailable
end program test_sv_greeks
