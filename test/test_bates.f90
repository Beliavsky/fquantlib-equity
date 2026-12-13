program test_bates
    use, intrinsic :: iso_fortran_env, only: int64,iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired
    use qf_heston, only: heston_price,heston_price_strip
    use qf_bates, only: bates_price,bates_price_strip,bates_jumps,heston_parameters,heston_result
    implicit none
    type(heston_parameters), parameter :: model = heston_parameters(.032_dp,1.4_dp,.045_dp,.55_dp,-.72_dp)
    type(heston_parameters), parameter :: deterministic = heston_parameters(.032_dp,1.4_dp,.045_dp,0._dp,-.72_dp)
    type(bates_jumps), parameter :: jump = bates_jumps(.8_dp,-.14_dp,.23_dp)
    type(bates_jumps), parameter :: no_jump = bates_jumps(0._dp,-.14_dp,.23_dp)
    type(bates_jumps), parameter :: certain_zero = bates_jumps(.8_dp,0._dp,0._dp)
    real(dp), parameter :: s=100._dp,r=.03_dp,q=.012_dp
    real(dp), parameter :: strikes(3) = [80._dp,100._dp,120._dp],times(3)=[1._dp/12,.5_dp,2._dp]
    real(dp), parameter :: reference(3,3) = reshape([20.3697806421_dp,2.6835340436_dp,.0851902876_dp, &
        22.5760715215_dp,7.9265125252_dp,1.0555583281_dp,28.7539950045_dp,17.2836512070_dp,9.2149177293_dp],[3,3])
    real(dp), parameter :: c_mixture(3) = [22.2940189727_dp,8.0060487588_dp,1.7529740809_dp]
    real(dp), parameter :: p_mixture(3) = [1.7011777356_dp,7.1154463137_dp,20.5646104279_dp]
    type(heston_result) :: strip(6),calls(3),puts(3),answer,before,baseline(6)
    integer, parameter :: sides(6) = [1,1,1,-1,-1,-1]
    type(bates_jumps) :: j
    type(heston_parameters) :: p
    real(dp) :: parity(3),t,k,ref,max_error,sp,rr,qq
    integer :: i,unit,ios,side,nf,ns,n
    integer(int64) :: ncf,basecf

    do i=1,3
        t = times(i)
        calls = bates_price(qf_call,s,strikes,t,r,q,model,jump)
        puts = bates_price(qf_put,s,strikes,t,r,q,model,jump)
        if (any(calls%status /= qf_ok) .or. any(puts%status /= qf_ok)) error stop 'Bates scalar availability'
        if (maxval(abs(calls%price-reference(:,i))) > 2.0e-8_dp) error stop 'Bates independent Riccati prices'
        parity = s*exp(-q*t)-strikes*exp(-r*t)
        if (maxval(abs(calls%price-puts%price-parity)) > 3.0e-13_dp) error stop 'Bates parity'
        call bates_price_strip(sides,s,[strikes,strikes],t,r,q,model,jump,strip,ncf,nf)
        if (any(strip%status /= qf_ok) .or. nf /= 0) error stop 'Bates strip availability'
        if (maxval(abs(strip%price-[calls%price,puts%price])) > 2.0e-8_dp) error stop 'Bates scalar versus strip'
        if (ncf >= sum(calls%evaluations)+sum(puts%evaluations)) error stop 'Bates strip share'
        call heston_price_strip(sides,s,[strikes,strikes],t,r,q,model,baseline,basecf,ns)
        call bates_price_strip(sides,s,[strikes,strikes],t,r,q,model,no_jump,strip,ncf,nf)
        if (any(baseline%price /= strip%price) .or. basecf /= ncf .or. ns /= nf) error stop 'Bates strip no jumps'
        before = heston_price(qf_put,s,100._dp,t,r,q,model)
        answer = bates_price(qf_put,s,100._dp,t,r,q,model,certain_zero)
        if (before%price /= answer%price .or. before%evaluations /= answer%evaluations) error stop 'Zero jump size'
    end do
    calls = bates_price(qf_call,s,strikes,.5_dp,r,q,deterministic,jump)
    puts = bates_price(qf_put,s,strikes,.5_dp,r,q,deterministic,jump)
    if (any(calls%status /= qf_ok) .or. any(puts%status /= qf_ok)) error stop 'Poisson mixture results'
    if (any(calls%evaluations /= 0) .or. any(puts%evaluations /= 0)) error stop 'Poisson mixture used Fourier'
    if (maxval(abs(calls%price-c_mixture)) > 3.0e-9_dp) error stop 'Poisson mixture call'
    if (maxval(abs(puts%price-p_mixture)) > 3.0e-9_dp) error stop 'Poisson mixture put'
    j = bates_jumps(3._dp,.2_dp,.8_dp)
    answer = bates_price(qf_call,s,s,2._dp,r,q,deterministic,j,1.0e-13_dp)
    if (answer%status /= qf_ok .or. abs(answer%price-79.7028951451_dp) > 1.0e-10_dp) error stop 'Tilted call tail'
    answer = bates_price(qf_put,s,s,2._dp,r,q,deterministic,j,1.0e-13_dp)
    if (answer%status /= qf_ok .or. abs(answer%price-76.2507775278_dp) > 1.0e-10_dp) error stop 'Poisson put tail'
    p = heston_parameters(0._dp,1.4_dp,0._dp,.55_dp,-.72_dp)
    j = bates_jumps(2._dp,-.1_dp,0._dp)
    before = bates_price(qf_call,s,s,.5_dp,r,q,p,j)
    j%log_stddev=1.0e-12_dp
    answer = bates_price(qf_call,s,s,.5_dp,r,q,p,j)
    if (before%status /= qf_ok .or. answer%status /= qf_ok) error stop 'Fixed log jump'
    if (abs(before%price-answer%price) > 1.0e-10_dp) error stop 'Fixed log jump continuity'
    answer = bates_price(qf_call,s,90._dp,0._dp,r,q,model,jump)
    if (answer%status /= qf_expired .or. answer%price /= 10) error stop 'Bates expiry'
    j%intensity = -1
    answer = bates_price(qf_call,s,s,.5_dp,r,q,model,j)
    if (answer%status /= qf_invalid .or. .not. ieee_is_nan(answer%price)) error stop 'Negative jump intensity'

    open(newunit=unit,file='fixtures/bates_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    n=0
    max_error=0
    do
        read(unit,*,iostat=ios) side,sp,k,t,rr,qq,p%v0,p%kappa,p%theta,p%sigma,p%rho,j%intensity,j%log_mean,j%log_stddev,ref
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'Invalid Bates fixture'
        answer=bates_price(side,sp,k,t,rr,qq,p,j)
        if (answer%status /= qf_ok) error stop 'QuantLib fixture no price'
        max_error=max(max_error,abs(answer%price-ref))
        n=n+1
    end do
    close(unit)
    if (n /= 48 .or. max_error > 2.0e-7_dp) error stop 'QuantLib Bates price regression'
    print '(a,i0,a,es10.3)', 'Bates: independent limits, strip sharing and ',n,' QuantLib prices; max error ',max_error
end program test_bates
