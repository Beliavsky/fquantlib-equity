program test_sv_bermudan_calendar_cash
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_heston_lsm, only: heston_lsm_result,sv_mc_position,bates_bermudan_mc_position
    use qf_sv_mc_calendar
    implicit none
    real(dp), parameter :: t(2)=[.5_dp,.75_dp],k(2)=[100._dp,100._dp],w(2)=[-1._dp,1.25_dp]
    integer, parameter :: calls(2)=[qf_call,qf_call],rights(2)=[qf_put,qf_call],np=262144
    real(dp), parameter :: r=.04_dp,lambda=.9_dp,jump_size=.75_dp,drift=r-lambda*(jump_size-1)
    type(heston_parameters) :: model
    type(bates_jumps) :: jump
    type(exercise_schedule) :: empty(2),early(2),common(2)
    type(cash_dividends) :: divs,one,zero,last
    type(calendar_mc_result) :: result,base,before,only
    type(heston_lsm_result) :: legs(2)
    type(sv_mc_position) :: pos
    real(dp) :: vd,extra,x(2),mean,sd,fraction(2),se
    integer :: status
    call make_exercise_schedule([real(dp)::],empty(1),status)
    empty(2)=empty(1)
    call make_cash_dividends([.5_dp,.6_dp],[8._dp,6._dp],divs,status)
    if (status/=qf_ok) error stop 'cash fixture'
    call make_cash_dividends([.5_dp],[8._dp],one,status)
    call make_cash_dividends([.5_dp],[0._dp],zero,status)
    call make_cash_dividends([.75_dp],[4._dp],last,status)
    model=heston_parameters(0._dp,1._dp,0._dp,0._dp,0._dp)
    vd=8*exp(-r*.5_dp)
    extra=6*exp(-r*.6_dp)
    x=120-k*exp(-r*t)
    result=heston_bermudan_mc_calendar(calls,120._dp,k,t,r,0._dp,model,w,empty,paths=2048,dividends=divs)
    before=heston_bermudan_mc_calendar(calls,120._dp,k,t,r,0._dp,model,w,empty,paths=2048, &
        dividends=divs,expiry_before_cash=.true.)
    only=heston_bermudan_mc_calendar(calls,120._dp,k,t,r,0._dp,model,w,empty,paths=2048,dividends=one)
    call exact_prices(result,x-[vd,vd+extra])
    call exact_prices(before,x-[0._dp,vd+extra])
    call exact_prices(only,x-vd)
    if (result%legs(1)%price/=only%legs(1)%price .or. before%legs(2)%price/=result%legs(2)%price .or. &
        result%event_count/=3 .or. result%training_paths/=0) error stop 'dividend must not affect wrong leg'
    print '(a,4f14.8)', 'Cash/expiry deterministic: short pre/post, long without/with later cash ', &
        before%legs(1)%price,result%legs(1)%price,only%legs(2)%price,result%legs(2)%price
    result=heston_bermudan_mc_calendar(calls,120._dp,k,t,r,0._dp,model,w,empty,paths=2048,dividends=last)
    before=heston_bermudan_mc_calendar(calls,120._dp,k,t,r,0._dp,model,w,empty,paths=2048, &
        dividends=last,expiry_before_cash=.true.)
    call exact_prices(result,x-[0._dp,4*exp(-r*.75_dp)])
    call exact_prices(before,x)

    call make_exercise_schedule([.25_dp],early(1),status)
    call make_exercise_schedule([.50_dp],early(2),status)
    model=heston_parameters(0._dp,1._dp,0._dp,.25_dp,-.5_dp)
    jump=bates_jumps(lambda,log(jump_size),0._dp)
    result=bates_bermudan_mc_calendar(rights,100._dp,k,t,r,0._dp,model,jump,w,early,65536,np,48,17, &
        dividends=one,exercise_before_cash=.true.,expiry_before_cash=.true.)
    call oracle(mean,sd,fraction)
    se=sd/sqrt(real(np,dp))
    if (result%position%status/=qf_ok) error stop 'pure jump status'
    if (abs(result%position%price-mean)>4*se+.01_dp .or. abs(result%position%standard_error/se-1)>.03_dp) &
        error stop 'pure jump paired oracle'
    if (any(abs(result%legs%early_exercise_fraction-fraction)>.012_dp) .or. fraction(2)<.01_dp) &
        error stop 'pure jump exercise decisions'
    print '(a,4f14.8)', 'Cash Bates paired: exact/MC price, exact/MC SE ', &
        mean,result%position%price,se,result%position%standard_error

    base=bates_bermudan_mc_calendar(rights,100._dp,k,t,r,0._dp,model,jump,w,early,4096,8192,24,27)
    result=bates_bermudan_mc_calendar(rights,100._dp,k,t,r,0._dp,model,jump,w,early,4096,8192,24,27, &
        dividends=zero,exercise_before_cash=.true.,expiry_before_cash=.true.)
    if (result%position%status/=qf_ok .or. result%position%price/=base%position%price .or. &
        result%position%standard_error/=base%position%standard_error) error stop 'ignore zero cash without changing streams'
    common(1)=early(1)
    common(2)=common(1)
    call bates_bermudan_mc_position(rights,100._dp,k,.75_dp,r,0._dp,model,jump,w,legs,pos,common(1),4096,8192,24,27,divs,.true.)
    result=bates_bermudan_mc_calendar(rights,100._dp,k,[.75_dp,.75_dp],r,0._dp,model,jump,w,common,4096,8192,24,27, &
        dividends=divs,exercise_before_cash=.true.)
    if (result%position%status/=qf_ok .or. result%position%price/=pos%price .or. &
        result%position%standard_error/=pos%standard_error) error stop 'common cash dispatch'
    call make_cash_dividends([.20_dp],[1.e20_dp],divs,status)
    result=bates_bermudan_mc_calendar(rights,100._dp,k,t,r,0._dp,model,jump,w,early,4096,8192,24,27,dividends=divs)
    call exact_prices(result,[100*exp(-r*.25_dp),0._dp])
    call make_cash_dividends([.8_dp],[1._dp],divs,status)
    result=bates_bermudan_mc_calendar(rights,100._dp,k,t,r,0._dp,model,jump,w,early,dividends=divs)
    if (result%position%status/=qf_invalid) error stop 'cash beyond horizon'
contains
    subroutine exact_prices(out,expected)
        type(calendar_mc_result), intent(in) :: out
        real(dp), intent(in) :: expected(2)
        if (out%position%status/=qf_ok .or. any(abs(out%legs%price-expected)>1.e-11_dp) .or. &
            out%position%standard_error>1.e-13_dp) error stop 'deterministic cash witness'
    end subroutine exact_prices

    ! The put's terminal value uses the pre-drop stock at .50; the
    ! call at .50 has a pre-drop obstacle but a post-drop continuation.
    pure elemental function continuation(side,s,dt) result(v)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,dt
        real(dp) :: v,p
        integer :: j
        p=exp(-lambda*dt)
        v=0
        do j=0,18
            v=v+p*max(0._dp,side*(s*exp(drift*dt)*jump_size**j-100))
            p=p*lambda*dt/(j+1)
        end do
        v=v*exp(-r*dt)
    end function continuation

    pure subroutine oracle(mean,sd,fraction)
        real(dp), intent(out) :: mean,sd,fraction(2)
        real(dp) :: a,b,c,x,y,z,put,call_pay,pay,m2,weight
        integer :: i,j,k
        logical :: stop_put,stop_call
        mean=0
        m2=0
        fraction=0
        a=exp(-lambda*.25_dp)
        do i=0,16
            x=100*exp(drift*.25_dp)*jump_size**i
            stop_put=max(0._dp,100-x)>continuation(qf_put,x,.25_dp)
            b=exp(-lambda*.25_dp)
            do j=0,16
                y=x*exp(drift*.25_dp)*jump_size**j
                z=max(0._dp,y-8)
                stop_call=max(0._dp,y-100)>continuation(qf_call,z,.25_dp)
                c=exp(-lambda*.25_dp)
                do k=0,16
                    put=max(0._dp,100-y)*exp(-r*.50_dp)
                    if (stop_put) put=max(0._dp,100-x)*exp(-r*.25_dp)
                    call_pay=max(0._dp,z*exp(drift*.25_dp)*jump_size**k-100)*exp(-r*.75_dp)
                    if (stop_call) call_pay=max(0._dp,y-100)*exp(-r*.50_dp)
                    pay=-put+1.25_dp*call_pay
                    weight=a*b*c
                    mean=mean+weight*pay
                    m2=m2+weight*pay*pay
                    if (stop_put) fraction(1)=fraction(1)+weight
                    if (stop_call) fraction(2)=fraction(2)+weight
                    c=c*lambda*.25_dp/(k+1)
                end do
                b=b*lambda*.25_dp/(j+1)
            end do
            a=a*lambda*.25_dp/(i+1)
        end do
        sd=sqrt(m2-mean*mean)
    end subroutine oracle
end program test_sv_bermudan_calendar_cash
