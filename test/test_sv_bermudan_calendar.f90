program test_sv_bermudan_calendar
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_heston_lsm, only: heston_lsm_result,sv_mc_position,bates_bermudan_mc_position
    use qf_sv_mc_calendar
    implicit none
    integer, parameter :: rights(2)=[qf_put,qf_put],np=262144
    real(dp), parameter :: k(2)=[100._dp,102._dp],t(2)=[.50_dp,.75_dp],w(2)=[-1._dp,1.25_dp]
    real(dp), parameter :: s=100._dp,r=.09_dp,q=.01_dp,lambda=.9_dp,jump_size=.75_dp,drift=r-q-lambda*(jump_size-1)
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(exercise_schedule) :: decisions(2),empty(2),common(2),invalid(2)
    type(calendar_mc_result) :: mc,other,euro
    type(heston_lsm_result) :: legs(2)
    type(sv_mc_position) :: pos
    real(dp) :: exact,sd,fraction(2),se
    integer :: status,i

    model=heston_parameters(.035_dp,1.4_dp,.05_dp,.50_dp,-.65_dp)
    jump=bates_jumps(.85_dp,-.11_dp,.20_dp)
    call make_exercise_schedule([real(dp)::],empty(1),status)
    empty(2)=empty(1)
    euro=bates_european_mc_calendar(rights,s,k,t,r,q,model,jump,w,8192,24,51)
    mc=bates_bermudan_mc_calendar(rights,s,k,t,r,q,model,jump,w,empty,4096,8192,24,51)
    if (euro%position%status/=qf_ok .or. mc%position%status/=qf_ok .or. &
        mc%position%price/=euro%position%price .or. mc%position%standard_error/=euro%position%standard_error .or. &
        any(mc%legs%price/=euro%legs%price) .or. mc%training_paths/=0) error stop 'European path reduction'

    call make_exercise_schedule([.23_dp,.5_dp],common(1),status)
    common(2)=common(1)
    call bates_bermudan_mc_position(rights,s,k,.75_dp,r,q,model,jump,w,legs,pos,common(1),4096,8192,24,51)
    mc=bates_bermudan_mc_calendar(rights,s,k,[.75_dp,.75_dp],r,q,model,jump,w,common,4096,8192,24,51)
    if (pos%status/=qf_ok .or. mc%position%status/=qf_ok .or. mc%position%price/=pos%price .or. &
        mc%position%standard_error/=pos%standard_error .or. mc%training_paths/=4096) error stop 'common position reduction'
    do i=1,2
        if (mc%legs(i)%price/=legs(i)%estimate%price .or. &
            mc%legs(i)%early_exercise_fraction/=legs(i)%estimate%early_exercise_fraction) error stop 'common leg reduction'
    end do

    model=heston_parameters(0._dp,1._dp,0._dp,.3_dp,-.5_dp)
    jump=bates_jumps(lambda,log(jump_size),0._dp)
    call make_exercise_schedule([.25_dp],decisions(1),status)
    call make_exercise_schedule([.40_dp],decisions(2),status)
    call oracle(exact,sd,fraction)
    se=sd/sqrt(real(np,dp))
    mc=bates_bermudan_mc_calendar(rights,s,k,t,r,q,model,jump,w,decisions,65536,np,64,51)
    if (mc%position%status/=qf_ok .or. mc%expiry_count/=2 .or. mc%event_count/=4 .or. mc%simulation_steps/=4) &
        error stop 'mixed event grid'
    if (abs(mc%position%price-exact)>4*se+.01_dp .or. abs(mc%position%standard_error/se-1)>.025_dp) &
        error stop 'independent stopping portfolio moments'
    if (any(abs(mc%legs%early_exercise_fraction-fraction)>.012_dp) .or. any(fraction<.02_dp)) &
        error stop 'exercise date or early decisions lost'
    print '(a,6f14.8)', 'Bermudan calendar: exact and MC price, exact and MC SE, leg early fractions ', &
        exact,mc%position%price,se,mc%position%standard_error,mc%legs%early_exercise_fraction
    other=bates_bermudan_mc_calendar(rights,s,k(2:1:-1),t(2:1:-1),r,q,model,jump,w(2:1:-1), &
        decisions(2:1:-1),65536,np,64,51)
    if (other%position%status/=qf_ok .or. other%position%price/=mc%position%price .or. &
        other%position%standard_error/=mc%position%standard_error) error stop 'schedule/leg order'

    call make_exercise_schedule([.50_dp],invalid(1),status)
    invalid(2)=empty(2)
    other=heston_bermudan_mc_calendar(rights,s,k,t,r,q,model,w,invalid)
    if (other%position%status/=qf_invalid) error stop 'exercise at expiry should be rejected'
contains
    pure logical function take(s0,strike,dt) result(exercise)
        real(dp), intent(in) :: s0,strike,dt
        real(dp) :: value,p
        integer :: j
        p=exp(-lambda*dt)
        value=0
        do j=0,16
            value=value+p*max(0._dp,strike-s0*exp(drift*dt)*jump_size**j)
            p=p*lambda*dt/(j+1)
        end do
        exercise=max(0._dp,strike-s0)>value*exp(-r*dt)
    end function take

    pure subroutine oracle(value,sd,early)
        real(dp), intent(out) :: value,sd,early(2)
        real(dp) :: m2
        integer :: count(4)
        value=0
        m2=0
        early=0
        call enumerate(1,1._dp,count,value,m2,early)
        sd=sqrt(m2-value*value)
    end subroutine oracle

    pure recursive subroutine enumerate(i,weight,counts,value,m2,early)
        integer, intent(in) :: i
        integer, intent(inout) :: counts(4)
        real(dp), intent(in) :: weight
        real(dp), intent(inout) :: value,m2,early(2)
        real(dp), parameter :: nodes(0:4)=[0._dp,.25_dp,.40_dp,.50_dp,.75_dp]
        real(dp) :: mass,dt,x,y(2),combined
        integer :: c,j,l
        if (i<=4) then
            dt=nodes(i)-nodes(i-1)
            mass=exp(-lambda*dt)
            do j=0,12
                counts(i)=j
                call enumerate(i+1,weight*mass,counts,value,m2,early)
                mass=mass*lambda*dt/(j+1)
            end do
            return
        end if
        do c=1,2
            x=s*exp(drift*nodes(c))*jump_size**sum(counts(:c))
            l=c+2
            if (take(x,k(c),nodes(l)-nodes(c))) then
                l=c
                early(c)=early(c)+weight
            end if
            x=s*exp(drift*nodes(l))*jump_size**sum(counts(:l))
            y(c)=exp(-r*nodes(l))*max(0._dp,k(c)-x)
        end do
        combined=sum(w*y)
        value=value+weight*combined
        m2=m2+weight*combined**2
    end subroutine enumerate
end program test_sv_bermudan_calendar
