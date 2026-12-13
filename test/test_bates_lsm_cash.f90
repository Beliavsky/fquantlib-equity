program test_bates_lsm_cash
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_bates_lsm, only: bates_bermudan_mc,bates_jumps,heston_parameters,heston_lsm_result, &
        cash_dividends,make_cash_dividends
    use qf_heston_lsm, only: heston_bermudan_mc
    use qf_heston_fd, only: bates_fd_price,heston_fd_result
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    real(dp), parameter :: t=.75_dp,r=.04_dp,q=0._dp,s=100._dp,k=100._dp,lambda=.9_dp,mu=log(.75_dp)
    real(dp), parameter :: drift=r-q-lambda*(exp(mu)-1)
    real(dp), parameter :: times(4)=[.20_dp,.35_dp,.50_dp,t],cash(4)=[8._dp,0._dp,6._dp,0._dp]
    type(heston_parameters) :: model
    type(bates_jumps) :: j
    type(cash_dividends) :: divs,moved,zero,huge_cash,bad
    type(exercise_schedule) :: schedule,single
    type(heston_lsm_result) :: value,a,b
    type(heston_fd_result) :: fd
    real(dp) :: ref(2,3),x,y,expected,rr
    integer :: status,right,side,case_no,i
    logical :: before
    call make_cash_dividends([times(1),times(3)],[cash(1),cash(3)],divs,status)
    if (status/=qf_ok) error stop 'cash fixture definition'
    call make_cash_dividends([times(2),times(3)],[cash(1)*exp(drift*(times(2)-times(1))),cash(3)],moved,status)
    call make_cash_dividends([times(1)],[0._dp],zero,status)
    call make_exercise_schedule(times(2:3),schedule,status)
    if (status/=qf_ok) error stop 'exercise fixture definition'
    model=heston_parameters(0._dp,1._dp,0._dp,.25_dp,-.5_dp)
    j=bates_jumps(lambda,mu,0._dp)

    ! One jump on either side of a cash-only date does not commute.
    x=(s*exp(drift*times(1)+mu)-cash(1))*exp(drift*(times(2)-times(1)))
    y=(s*exp(drift*times(1))-cash(1))*exp(drift*(times(2)-times(1)))
    y=y*exp(mu)
    if (abs(x-73.964650477360_dp)>2.e-11_dp .or. abs(y-76.045751685403_dp)>2.e-11_dp) &
        error stop 'forced-count event ordering oracle'
    ref=reshape([3.123496288528_dp,13.985497001335_dp,3.441223196949_dp,13.985497001336_dp, &
                 3.123496288528_dp,14.338923329504_dp],shape(ref))
    do case_no=1,3
        before=case_no==2
        do right=1,2
            side=merge(qf_call,qf_put,right==1)
            expected=oracle(side,s,1,0._dp,case_no/=1,before)
            if (abs(expected-ref(right,case_no))>1.e-10_dp) error stop 'independent count sum'
            if (case_no==1) then
                value=bates_bermudan_mc(side,s,k,t,r,q,model,j,pricing_paths=262144,seed=51,dividends=divs)
                if (value%estimate%training_paths/=0 .or. value%simulation_steps/=3) error stop 'cash-only path'
            else
                value=bates_bermudan_mc(side,s,k,t,r,q,model,j,schedule,65536,262144,64,51,divs,before)
                if (value%simulation_steps/=4) error stop 'merged cash and exercise grid'
            end if
            call check(value,expected,case_no,side)
            if (case_no==2 .and. right==1) then
                if (abs(value%estimate%early_exercise_fraction-exp(-lambda*times(3)))>.012_dp) &
                    error stop 'pre-dividend call decision'
            end if
            if (case_no==3 .and. right==2) then
                if (abs(value%estimate%early_exercise_fraction-(1-exp(-lambda*times(3))))>.012_dp) &
                    error stop 'post-dividend put decision'
            end if
        end do
    end do

    ! Shift the first cash event without changing the no-jump stock. An
    ! implementation that accidentally aggregates across t=.20 cannot pass
    ! both put tests. A call alone does not distinguish these paths.
    a=bates_bermudan_mc(qf_put,s,k,t,r,q,model,j,pricing_paths=524288,seed=78,dividends=divs)
    b=bates_bermudan_mc(qf_put,s,k,t,r,q,model,j,pricing_paths=524288,seed=78,dividends=moved)
    call check(a,ref(2,1),4,qf_put)
    call check(b,14.257916832771_dp,5,qf_put)
    if (b%estimate%price-a%estimate%price<.15_dp) error stop 'incorrect aggregation across cash-only date'

    model=heston_parameters(.035_dp,1.4_dp,.05_dp,.50_dp,-.65_dp)
    a=bates_bermudan_mc(qf_call,s,k,t,r,q,model,j,schedule,4096,16384,24,31)
    b=bates_bermudan_mc(qf_call,s,k,t,r,q,model,j,schedule,4096,16384,24,31,zero,.true.)
    if (a%estimate%status/=qf_ok .or. b%estimate%status/=qf_ok .or. a%estimate%price/=b%estimate%price .or. &
        a%estimate%standard_error/=b%estimate%standard_error) error stop 'zero cash changed seeded result'
    a=heston_bermudan_mc(qf_put,s,k,t,r,q,model,schedule,4096,16384,24,31,divs,.true.)
    b=bates_bermudan_mc(qf_put,s,k,t,r,q,model,bates_jumps(0._dp,mu,0._dp),schedule,4096,16384,24,31,divs,.true.)
    if (a%estimate%status/=qf_ok .or. b%estimate%status/=qf_ok .or. a%estimate%price/=b%estimate%price .or. &
        a%estimate%standard_error/=b%estimate%standard_error .or. &
        a%estimate%early_exercise_fraction/=b%estimate%early_exercise_fraction) error stop 'zero jump cash limit'

    call make_cash_dividends([.20_dp],[1.e30_dp],huge_cash,status)
    call make_exercise_schedule([.35_dp],single,status)
    do i=1,2
        rr=merge(.04_dp,-.04_dp,i==1)
        expected=k*exp(-rr*merge(.35_dp,t,i==1))
        value=bates_bermudan_mc(qf_put,s,k,t,rr,q,model,j,single,4096,8192,24,89,huge_cash)
        if (value%estimate%status/=qf_ok .or. abs(value%estimate%price-expected)>1.e-12_dp .or. &
            value%estimate%standard_error/=0) error stop 'absorbed spot with positive or negative rate'
    end do
    b=bates_bermudan_mc(qf_put,s,k,t,r,q,model,j,dividends=bad)
    if (b%estimate%status/=qf_invalid) error stop 'uninitialized cash schedule'
    call make_cash_dividends([t],[2._dp],bad,status)
    b=bates_bermudan_mc(qf_put,s,k,t,r,q,model,j,dividends=bad)
    if (b%estimate%status/=qf_invalid) error stop 'cash at expiry'

    j=bates_jumps(.85_dp,-.11_dp,.20_dp)
    do i=1,2
        side=merge(qf_call,qf_put,i==1)
        before=i==1
        value=bates_bermudan_mc(side,s,k,t,r,q,model,j,schedule,49152,131072,48,89,divs,before)
        fd=bates_fd_price(side,s,k,t,r,q,model,j,spot_steps=220,variance_steps=70,time_steps=340, &
            exercise=schedule,dividends=divs,exercise_before_cash=before)
        if (fd%status/=qf_ok) error stop 'stochastic cash grid status'
        call check(value,fd%price,5+i,side,.09_dp)
    end do
contains
    pure recursive function oracle(side,s0,i,prev,early,before) result(v)
        integer, intent(in) :: side,i
        real(dp), intent(in) :: s0,prev
        logical, intent(in) :: early,before
        real(dp) :: v,dt,a,w,pre,post,cont,pay
        integer :: n
        dt=times(i)-prev
        a=lambda*dt
        w=exp(-a)
        v=0
        do n=0,14
            pre=s0*exp(drift*dt+n*mu)
            post=max(0._dp,pre-cash(i))
            if (i==size(times)) then
                cont=max(0._dp,side*(post-k))
            else
                cont=oracle(side,post,i+1,times(i),early,before)
                if (early .and. (i==2 .or. i==3)) then
                    pay=max(0._dp,side*(merge(pre,post,before)-k))
                    cont=max(cont,pay)
                end if
            end if
            v=v+w*cont
            w=w*a/(n+1)
        end do
        v=v*exp(-r*dt)
    end function oracle

    subroutine check(mc,target,kind,side,wiggle)
        type(heston_lsm_result), intent(in) :: mc
        real(dp), intent(in) :: target
        integer, intent(in) :: kind,side
        real(dp), intent(in), optional :: wiggle
        real(dp) :: tol
        if (mc%estimate%status/=qf_ok) error stop 'cash simulation status'
        tol=.006_dp
        if (present(wiggle)) tol=wiggle
        print '(a,2i3,4f13.7)', 'Bates cash case ',kind,side,target,mc%estimate%price, &
            mc%estimate%standard_error,mc%estimate%early_exercise_fraction
        if (abs(mc%estimate%price-target)>4*mc%estimate%standard_error+tol) error stop 'cash benchmark price'
    end subroutine check
end program test_bates_lsm_cash
