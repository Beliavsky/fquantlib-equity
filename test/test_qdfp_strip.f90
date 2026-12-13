program test_qdfp_strip
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_put,qf_call
    use qf_qdfp, only: qdfp_result,qdfp_price,qdfp_strip,qdfp_domain,qdfp_deterministic,qdfp_fixed_point,qdfp_european
    implicit none
    integer, parameter :: n=44, markets=6
    integer :: u,rc,i,m,label,side(n),checked_puts,checked_calls
    real(dp) :: s,t,r,q,v,s0,t0,r0,q0,v0,k(n),ref(n),worst_reference,worst_scalar,worst_boundary,nan
    type(qdfp_result) :: batch(n),scalar(n),reverse(n),x(4),lost(2),empty(0)
    logical :: previously_exercise,exercise

    open(newunit=u,file='fixtures/qdfp_mixed_strips_quantlib_141.csv',status='old',action='read')
    read(u,*)
    worst_reference=0; worst_scalar=0; worst_boundary=0
    checked_puts=0; checked_calls=0
    do m=1,markets
        do i=1,n
            read(u,*,iostat=rc) label,side(i),s,k(i),t,r,q,v,ref(i)
            if (rc/=0 .or. label/=m) error stop 'invalid strip reference row'
            if (i==1) then
                s0=s; t0=t; r0=r; q0=q; v0=v
            else if (any([s,t,r,q,v]/=[s0,t0,r0,q0,v0])) then
                error stop 'reference strip does not share market inputs'
            end if
        end do
        batch=qdfp_strip(side,s,k,t,r,q,v)
        scalar=qdfp_price(side,s,k,t,r,q,v)
        if (any(batch%status/=qf_ok) .or. any(scalar%status/=qf_ok)) error stop 'incomplete strip'
        if (any(batch%branch/=scalar%branch)) error stop 'strip branch mismatch'
        worst_scalar=max(worst_scalar,maxval(abs(batch%raw_price-scalar%raw_price)))
        worst_reference=max(worst_reference,maxval(abs(batch%raw_price-ref)))
        reverse=qdfp_strip(side(n:1:-1),s,k(n:1:-1),t,r,q,v)
        if (any(batch%price/=reverse(n:1:-1)%price)) error stop 'strip result depends on strike order'
        do i=1,n
            if (batch(i)%branch==qdfp_fixed_point) then
                worst_boundary=max(worst_boundary,abs(batch(i)%exercise_boundary-scalar(i)%exercise_boundary))
            else
                if (.not. ieee_is_nan(batch(i)%exercise_boundary)) error stop 'unexpected shortcut boundary'
            end if
            if (batch(i)%price<max(batch(i)%raw_price,side(i)*(s-k(i)))) error stop 'strip floor not preserved'
        end do

        ! At the computed boundary classify approximate exercise, not
        ! prices merely close to intrinsic. Check each side independently.
        previously_exercise=.false.
        do i=2,n,2
            if (batch(i)%branch/=qdfp_fixed_point) cycle
            exercise=s<=batch(i)%exercise_boundary
            if (previously_exercise .and. .not. exercise) error stop 'put exercise ordering'
            if (exercise) checked_puts=checked_puts+1
            previously_exercise=exercise
        end do
        previously_exercise=.false.
        do i=n-1,1,-2
            if (batch(i)%branch/=qdfp_fixed_point) cycle
            exercise=s>=batch(i)%exercise_boundary
            if (previously_exercise .and. .not. exercise) error stop 'call exercise ordering'
            if (exercise) checked_calls=checked_calls+1
            previously_exercise=exercise
        end do
    end do
    read(u,*,iostat=rc)
    if (rc/=iostat_end .or. min(checked_puts,checked_calls)==0) error stop 'incomplete exercise ordering coverage'
    close(u)
    if (worst_scalar>2.e-8_dp .or. worst_reference>2.e-7_dp .or. worst_boundary>2.e-7_dp) &
        error stop 'strip price or boundary mismatch'

    nan=ieee_value(0._dp,ieee_quiet_nan)
    x=qdfp_strip([qf_call,0,qf_put,qf_put],100._dp,[100._dp,100._dp,nan,100._dp],1._dp,.05_dp,.02_dp,.25_dp)
    if (any(x%status/=[qf_ok,qf_invalid,qf_invalid,qf_ok])) error stop 'invalid row contaminated strip'
    x=qdfp_strip([qf_put,qf_put,qf_put,qf_put],100._dp,[90._dp,100._dp,110._dp,100._dp],0._dp,.05_dp,0._dp,.25_dp)
    if (any(x%branch/=qdfp_deterministic) .or. any(x%price/=[0._dp,0._dp,10._dp,0._dp])) error stop 'expiry'
    x=qdfp_strip([qf_call,qf_put,qf_put,qf_call],100._dp,[90._dp,90._dp,110._dp,110._dp],1._dp,.05_dp,0._dp,.25_dp)
    if (any(x%branch/=[qdfp_european,qdfp_fixed_point,qdfp_fixed_point,qdfp_european])) error stop 'mixed shortcuts'
    lost=qdfp_strip([qf_put],100._dp,[90._dp,110._dp],1._dp,.05_dp,.01_dp,.25_dp)
    if (any(lost%status/=qf_invalid)) error stop 'shape mismatch'
    lost=qdfp_strip([qf_put,qf_call],100._dp,[90._dp,110._dp],1._dp,-.05_dp,.01_dp,.25_dp)
    if (any(lost%status/=qdfp_domain)) error stop 'negative-rate scope'
    empty=qdfp_strip([integer::],100._dp,[real(dp)::],1._dp,.05_dp,.01_dp,.25_dp)

    print '(a,3(1x,es13.5))', 'QdFp strip: maximal differences vs QuantLib, scalar price, scalar trigger:', &
        worst_reference,worst_scalar,worst_boundary
    print '(a,2(1x,i0))', 'QdFp strip: exercised puts/calls at approximate boundary:',checked_puts,checked_calls
end program test_qdfp_strip
