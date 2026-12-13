program test_hybrid_hw_greeks
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_exercise, only: make_exercise_schedule
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_calendar_leg,hybrid_hw_portfolio_greeks,hybrid_hw_calendar_greeks
    implicit none
    integer, parameter :: paths=130000
    real(dp), parameter :: r=.05_dp,q=.018_dp,s0=100._dp,v0=.25_dp,kappa=1.8_dp,t1=.5_dp,t2=1.5_dp
    real(dp), parameter :: pi=acos(-1._dp)
    type(hybrid_hw_model) :: model
    type(hybrid_hw_calendar_leg) :: legs(4),mixed(2),one(1)
    type(hybrid_hw_portfolio_greeks) :: risk
    real(dp) :: delta_ref,se_ref,var1,var2,cov,t,k,fwd,sd,d1,response,delta_exact,vega_exact
    real(dp) :: coarse_ref,fine_ref
    integer :: i,st
    model=hybrid_hw_model(heston_parameters(v0*v0,kappa,v0*v0,0._dp,-.3_dp), &
        heston_hw_rate_parameters(.2_dp,0._dp),r,q,0._dp,t2)
    do i=1,4
        legs(i)%strike=100
        legs(i)%expiry=merge(t1,t2,i<=2)
        legs(i)%side=merge(qf_call,qf_put,mod(i,2)==1)
        legs(i)%quantity=merge(1._dp,-1._dp,i==1 .or. i==4)
        call make_exercise_schedule([real(dp)::],legs(i)%schedule,st)
        if (st/=qf_ok) error stop 'schedule'
    end do

    ! Expiry-only call-put pairs exactly replicate forwards on two dates.
    ! Their common-path delta is the signed sum of discounted stock/spot.
    ! Its sampling variance includes the overlap in the simulated returns.
    risk=hybrid_hw_calendar_greeks(legs,s0,model,0,paths,48,611,2._dp,4._dp)
    if (risk%delta%status/=qf_ok .or. risk%initial_vega%status/=qf_ok) error stop 'linear portfolio'
    delta_ref=exp(-q*t1)-exp(-q*t2)
    var1=exp(-2*q*t1)*(exp(v0**2*t1)-1)
    var2=exp(-2*q*t2)*(exp(v0**2*t2)-1)
    cov=exp(-q*(t1+t2))*(exp(v0**2*t1)-1)
    se_ref=sqrt((var1+var2-2*cov)/paths)
    if (abs(risk%delta%estimate-delta_ref)>4*se_ref) error stop 'paired delta mean'
    if (abs(risk%delta%standard_error/se_ref-1)>.025_dp) error stop 'paired delta SE'
    if (abs(risk%delta%step_change)>2.e-13_dp .or. risk%delta%step_change_se>2.e-13_dp) &
        error stop 'linear step check lost cross-bump covariance'
    print '(a,2f13.8)', 'Paired spot delta sampling SE (MC / exact): ',risk%delta%standard_error,se_ref

    ! Deterministic mean-reverting variance gives an analytic vol derivative.
    ! A mixed European portfolio makes the net vega nonzero.
    mixed=legs([1,4])
    mixed(2)%strike=105
    mixed(2)%quantity=-.6_dp
    risk=hybrid_hw_calendar_greeks(mixed,s0,model,0,paths,64,331,2._dp,6._dp)
    if (risk%delta%status/=qf_ok .or. risk%initial_vega%status/=qf_ok) error stop 'European portfolio'
    delta_exact=0
    vega_exact=0
    do i=1,2
        t=mixed(i)%expiry
        k=mixed(i)%strike
        fwd=s0*exp((r-q)*t)
        sd=v0*sqrt(t)
        d1=log(fwd/k)/sd+sd/2
        delta_exact=delta_exact+mixed(i)%quantity*exp(-q*t)*mixed(i)%side* &
            .5_dp*erfc(-mixed(i)%side*d1/sqrt(2._dp))
        response=v0*(1-exp(-kappa*t))/(kappa*sd)*.01_dp
        vega_exact=vega_exact+mixed(i)%quantity*exp(-q*t)*s0*exp(-d1*d1/2)/sqrt(2*pi)*response
    end do
    if (abs(risk%delta%estimate-delta_exact)>5*risk%delta%standard_error+.001_dp) error stop 'analytic delta'
    if (abs(risk%initial_vega%estimate-vega_exact)>5*risk%initial_vega%standard_error+.004_dp) error stop 'analytic vega'
    coarse_ref=vol_difference(mixed,.06_dp)
    fine_ref=vol_difference(mixed,.03_dp)
    if (abs(risk%initial_vega%step_change-(fine_ref-coarse_ref))>5*risk%initial_vega%step_change_se+.001_dp) &
        error stop 'paired two-width vega diagnostic'
    if (risk%initial_vega%step_change_se>=min(risk%initial_vega%coarse_se,risk%initial_vega%standard_error)) &
        error stop 'paired bump difference should cancel most sampling noise'
    print '(a,2f13.8)', 'Portfolio initial-vol vega (MC / analytic): ',risk%initial_vega%estimate,vega_exact

    ! A valuation-day exercise pays intrinsic for every bumped path.
    ! A second request with an infeasible vol bump must still report delta.
    one=mixed(2:2)
    one(1)%quantity=2
    call make_exercise_schedule([0._dp],one(1)%schedule,st)
    risk=hybrid_hw_calendar_greeks(one,60._dp,model,3500,8000,32,661,2._dp,4._dp)
    if (risk%delta%status/=qf_ok .or. risk%initial_vega%status/=qf_ok) error stop 'valuation day exercise'
    if (abs(risk%delta%estimate+2)>2.e-13_dp .or. risk%delta%standard_error>2.e-13_dp .or. &
        risk%initial_vega%estimate/=0 .or. risk%initial_vega%standard_error/=0) error stop 'intrinsic Greek'
    risk=hybrid_hw_calendar_greeks(one,60._dp,model,3500,8000,32,661,2._dp,30._dp)
    if (risk%delta%status/=qf_ok .or. risk%initial_vega%status/=qf_invalid) error stop 'qf vega status isolation'
contains
    pure function vol_difference(strip,bump) result(value)
        type(hybrid_hw_calendar_leg), intent(in) :: strip(:)
        real(dp), intent(in) :: bump
        real(dp) :: value,t,f,df,weight,plus,minus
        integer :: j
        value=0
        do j=1,size(strip)
            t=strip(j)%expiry
            f=s0*exp((r-q)*t)
            df=exp(-r*t)
            weight=(1-exp(-kappa*t))/kappa
            plus=v0**2*t+((v0+bump)**2-v0**2)*weight
            minus=v0**2*t+((v0-bump)**2-v0**2)*weight
            value=value+strip(j)%quantity*(black_price(strip(j)%side,f,strip(j)%strike,df,sqrt(plus))- &
                black_price(strip(j)%side,f,strip(j)%strike,df,sqrt(minus)))/(200*bump)
        end do
    end function vol_difference
end program test_hybrid_hw_greeks
