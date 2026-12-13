program test_bates_mc
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,black_price
    use qf_heston, only: bates_price,heston_result
    use qf_heston_mc, only: heston_european_mc
    use qf_bates_mc, only: bates_jumps,heston_parameters,bates_european_mc,heston_mc_result,bates_log_jump
    implicit none
    type(heston_parameters) :: models(3),det
    type(bates_jumps) :: jumps(3),jump
    type(heston_mc_result) :: mc,heston,put
    type(heston_result) :: ref
    integer :: i,n
    real(dp) :: x(2),t,strike,ivar,mass,lambda_t,eta,forward,expected
    real(dp), parameter :: s=100._dp,r=.035_dp,q=.014_dp
    jump=bates_jumps(.8_dp,-.14_dp,.23_dp)
    x=exp(bates_log_jump(.25_dp,jump,[0,2],-.4_dp))
    if (maxval(abs(x-[1.021700184847323_dp,.677978596447349_dp]))>2.e-14_dp) &
        error stop 'QuantLib conditional multiplier'
    if (.not. ieee_is_nan(bates_log_jump(1._dp,jump,-1,0._dp))) error stop 'negative count'

    models=[heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp), &
            heston_parameters(.04_dp,2._dp,.04_dp,.35_dp,.60_dp), &
            heston_parameters(.06_dp,.8_dp,.06_dp,.40_dp,-.30_dp)]
    jumps=[jump,bates_jumps(1.4_dp,.09_dp,.30_dp),bates_jumps(7.5_dp,-.045_dp,.13_dp)]
    heston=heston_european_mc(qf_call,s,103._dp,1._dp,r,q,models(1),4096,16,12)
    mc=bates_european_mc(qf_call,s,103._dp,1._dp,r,q,models(1),bates_jumps(0._dp,-.4_dp,.2_dp),4096,16,12)
    if (mc%status/=qf_ok .or. heston%status/=qf_ok) error stop 'Heston reduction status'
    if (mc%price/=heston%price .or. mc%standard_error/=heston%standard_error .or. &
        mc%mixed_mean/=heston%mixed_mean .or. mc%normalized_spot_mean/=heston%normalized_spot_mean) &
        error stop 'zero intensity Heston reduction'
    mc=bates_european_mc(qf_call,s,103._dp,1._dp,r,q,models(1),bates_jumps(9._dp,0._dp,0._dp),4096,16,12)
    if (mc%price/=heston%price .or. mc%standard_error/=heston%standard_error) error stop 'zero jump size reduction'
    mc=bates_european_mc(qf_call,s,90._dp,0._dp,r,q,models(1),jump)
    if (mc%status/=qf_ok .or. mc%price/=10 .or. mc%paths/=0) error stop 'expiry shortcut'
    mc=bates_european_mc(qf_call,s,90._dp,1._dp,r,q,models(1),bates_jumps(-1._dp,0._dp,0._dp))
    if (mc%status/=qf_invalid) error stop 'invalid intensity'
    mc=bates_european_mc(qf_call,s,90._dp,1._dp,r,q,models(1),bates_jumps(81._dp,0._dp,0._dp))
    if (mc%status/=qf_invalid) error stop 'unsupported Poisson mean'

    do i=1,3
        t=.25_dp+.3_dp*i
        strike=90+5*i
        mc=bates_european_mc(qf_call,s,strike,t,r,q,models(i),jumps(i),65536,32,10+i)
        put=bates_european_mc(qf_put,s,strike,t,r,q,models(i),jumps(i),65536,32,10+i)
        heston=heston_european_mc(qf_call,s,strike,t,r,q,models(i),65536,32,10+i)
        if (any([mc%status,put%status,heston%status]/=qf_ok)) error stop 'Bates MC status'
        if (mc%variance_mean/=heston%variance_mean .or. mc%variance_variance/=heston%variance_variance .or. &
            mc%quadratic_steps/=heston%quadratic_steps .or. mc%zero_atoms/=heston%zero_atoms) &
            error stop 'Bates jumps changed variance path'
        if (abs(mc%normalized_spot_mean-1)>4*mc%normalized_spot_se) error stop 'Bates stock martingale'
        forward=s*exp((r-q)*t)
        if (abs(mc%price-put%price-exp(-r*t)*(forward*mc%normalized_spot_mean-strike))>1.e-10_dp) &
            error stop 'sample put-call parity'
        ref=bates_price(qf_call,s,strike,t,r,q,models(i),jumps(i))
        call check('analytic Bates call',mc,ref%price,ref%status)
        ref=bates_price(qf_put,s,strike,t,r,q,models(i),jumps(i))
        call check('analytic Bates put ',put,ref%price,ref%status)
    end do

    ! With deterministic diffusion variance, conditioning on the Poisson
    ! count gives a sum of Black prices with conditional forwards/variances.
    ! Include a high-count and a pure-jump case.
    do i=1,2
        det=heston_parameters(.015_dp,2._dp,.07_dp,0._dp,-.7_dp)
        t=.8_dp
        jump=bates_jumps(1.8_dp,-.11_dp,.26_dp)
        if (i==2) then
            det%v0=0
            det%theta=0
            jump=bates_jumps(87.5_dp,-.035_dp,0._dp)
        end if
        mc=bates_european_mc(qf_put,s,105._dp,t,r,q,det,jump,131072,64,8+i)
        ivar=det%theta*t+(det%v0-det%theta)*(1-exp(-det%kappa*t))/det%kappa
        lambda_t=jump%intensity*t
        eta=jump%log_mean+.5_dp*jump%log_stddev**2
        mass=exp(-lambda_t)
        expected=0
        do n=0,240
            forward=s*exp((r-q)*t-lambda_t*(exp(eta)-1)+n*eta)
            expected=expected+mass*black_price(qf_put,forward,105._dp,exp(-r*t),sqrt(ivar+n*jump%log_stddev**2))
            mass=mass*lambda_t/(n+1)
        end do
        call check('Poisson/Black mixture',mc,expected,qf_ok)
        if (mc%steps/=1) error stop 'deterministic variance must use one step'
    end do
contains
    subroutine check(label,value,reference,status)
        character(*), intent(in) :: label
        type(heston_mc_result), intent(in) :: value
        real(dp), intent(in) :: reference
        integer, intent(in) :: status
        if (value%status/=qf_ok .or. status/=qf_ok .or. value%standard_error<=0) error stop 'reference status'
        print '(a,4f13.7)',label,reference,value%price,value%standard_error, &
            abs(value%price-reference)/value%standard_error
        if (abs(value%price-reference)>4*value%standard_error) error stop 'Bates MC reference price'
    end subroutine check
end program test_bates_mc
