! qf-equity extension: three-state held-out continuation policies under a
! single expiry-forward measure. Cash flows are compared in time-zero units.
module qf_hybrid_hw_bermudan
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_cash, only: cash_dividends,cash_event_grid,merge_cash_decisions,max_cash_events
    use qf_exercise, only: exercise_schedule,exercise_event_grid,make_exercise_schedule
    use qf_cash, only: make_cash_dividends
    use qf_dates, only: actual_365_fixed,valid_day
    use qf_discount, only: discount_curve,forward_path,discount_forward_path,curve_valuation_day,curve_valuation_mismatch, &
        curve_status_name,discount_point,discount_at
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_dated_price,bsm_hw_discount_price
    use qf_heston, only: heston_result,heston_hw_price
    use qf_mc_curves, only: prepare_mc_curve,integrate_mc_curve
    use qf_hybrid_hw_path, only: hybrid_hw_model,hybrid_hw_state,hybrid_hw_mc_result, &
        hybrid_hw_snapshots,hybrid_hw_european_strip,hybrid_hw_bond_ratio,hybrid_hw_bsm_grid_exact
    implicit none
    private
    integer, parameter :: terms=10
    type :: continuation_policy
        real(dp) :: center(3)=0,scale(3)=1,coef(terms)=0
        integer :: rank=0
    end type
    type, public :: hybrid_hw_bermudan_result
        real(dp) :: price,european,standard_error,premium,premium_error,early_fraction
        integer :: status,simulation_steps
    end type
    type, public :: hybrid_hw_market_shock
        ! 5 = +5% of spot; 2 = +0.02 in sqrt(v0), with theta fixed.
        real(dp) :: spot_pct=0,initial_vol_points=0
    end type
    type, public :: hybrid_hw_carry_scenario
        ! Unallocated paths use the scalar carry in the common model.
        type(forward_path), allocatable :: rate_path,yield_path
        type(hybrid_hw_market_shock) :: equity_shock
    end type
    type, public :: hybrid_hw_bump_estimate
        real(dp) :: estimate,standard_error,half_bump,coarse_estimate,coarse_se,step_change,step_change_se
        integer :: status
    end type
    type, public :: hybrid_hw_portfolio_greeks
        type(hybrid_hw_bump_estimate) :: delta,initial_vega
    end type
    public :: hybrid_hw_calendar_greeks,hybrid_hw_dated_calendar_greeks
    type, public :: hybrid_hw_scenario_result
        type(hybrid_hw_bermudan_result), allocatable :: legs(:)
        real(dp), allocatable :: leg_pnl(:)
        real(dp) :: price,standard_error,pnl,paired_error
        integer :: status,simulation_steps
    end type
    integer, parameter, public :: bsm_hw_early_exercise=201,bsm_hw_cash_dividend=202,bsm_hw_incomplete_portfolio=203
    integer, parameter, public :: heston_hw_correlated_rates=204
    type, public :: hybrid_hw_bsm_leg
        real(dp) :: unit_price,position_value,pnl
        integer :: status
    end type
    type, public :: hybrid_hw_bsm_scenario
        type(hybrid_hw_bsm_leg), allocatable :: legs(:)
        type(hybrid_hw_bsm_leg) :: total
        logical :: exact_model
    end type
    public :: hybrid_hw_dated_calendar_bsm,hybrid_hw_bsm_status_name,hybrid_hw_dated_calendar_heston
    type, public :: hybrid_hw_calendar_leg
        integer :: side=0
        real(dp) :: strike=0,quantity=0,expiry=0
        type(exercise_schedule) :: schedule
        logical :: exercise_before_cash=.false.,expiry_before_cash=.false.
    end type
    type, public :: hybrid_hw_dated_calendar_leg
        integer :: side=0
        real(dp) :: strike=0,quantity=0
        integer :: expiry=0
        integer, allocatable :: exercise_days(:)
        logical :: exercise_before_cash=.false.,expiry_before_cash=.false.
    end type
    type, public :: hybrid_hw_cv_diagnostic
        real(dp) :: mean=0,standard_error=0,paired_change=0,paired_error=0
        logical :: available=.false.
    end type
    type :: calendar_events
        integer, allocatable :: nodes(:)
        logical :: exercise_now_possible=.false.
    end type
    public :: hybrid_hw_calendar_scenarios,hybrid_hw_dated_calendar_scenarios
    integer, parameter, public :: hybrid_engine_mc=1,hybrid_engine_bsm=2,hybrid_engine_heston=3
    public :: hybrid_hw_dated_calendar_mixed,hybrid_hw_dated_calendar_cv
    public :: hybrid_hw_bermudan_scenarios,hybrid_hw_bermudan_dated_scenarios
    public :: hybrid_hw_bermudan_strip,hybrid_hw_bermudan,hybrid_hw_bermudan_dated_strip
contains
    pure function hybrid_hw_bermudan(side,spot,strike,model,schedule,training,pricing,steps,seed, &
        dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path) result(out)
        integer, intent(in) :: side,training,pricing,steps,seed
        real(dp), intent(in) :: spot,strike
        type(hybrid_hw_model), intent(in) :: model
        type(exercise_schedule), intent(in) :: schedule
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(hybrid_hw_bermudan_result) :: out,one(1)
        one=hybrid_hw_bermudan_strip([side],spot,[strike],model,schedule,training,pricing,steps,seed, &
            dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path)
        out=one(1)
    end function

    pure function hybrid_hw_bermudan_strip(side,spot,strike,model,schedule,training,pricing,steps,seed, &
        dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path) result(out)
        integer, intent(in) :: side(:),training,pricing,steps,seed
        real(dp), intent(in) :: spot,strike(:)
        type(hybrid_hw_model), intent(in) :: model
        type(exercise_schedule), intent(in) :: schedule
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(hybrid_hw_bermudan_result) :: out(size(strike))
        call evaluate_strip(side,spot,strike,model,schedule,training,pricing,steps,seed, &
            dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path,out)
    end function

    pure subroutine evaluate_strip(side,spot,strike,model,schedule,training,pricing,steps,seed, &
        dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path,out,quantity,portfolio)
        integer, intent(in) :: side(:),training,pricing,steps,seed
        real(dp), intent(in) :: spot,strike(:)
        type(hybrid_hw_model), intent(in) :: model
        type(exercise_schedule), intent(in) :: schedule
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(hybrid_hw_bermudan_result), intent(out) :: out(size(strike))
        real(dp), intent(in), optional :: quantity(:)
        real(dp), intent(out), optional :: portfolio(:)
        type(hybrid_hw_mc_result) :: eu(size(strike))
        type(hybrid_hw_model) :: market
        type(forward_path), allocatable :: rates,yields
        real(dp), allocatable :: ri(:),qi(:)
        type(hybrid_hw_state), allocatable :: tr(:,:),pr(:,:)
        real(dp), allocatable :: dates(:),tau(:),times(:),yield_df(:)
        real(dp), allocatable :: exercise_dates(:),cash_times(:),cash_tau(:),amounts(:),nodes(:),jumps(:),cash_steps(:)
        real(dp), allocatable :: exercise_tr(:,:),exercise_pr(:,:)
        integer, allocatable :: keep(:),decision(:)
        logical, allocatable :: past_last_cash(:),pre_ex(:)
        real(dp) :: nan,t,dt,from,finish,put_df
        integer :: i,j,c,n,nc,status,steps_here,nt,ntrain,which
        integer(int64) :: total,obs
        logical :: zero,before,before_t,need_train,ok,curved
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=hybrid_hw_bermudan_result(nan,nan,nan,nan,nan,nan,qf_invalid,0)
        if (present(portfolio)) portfolio=0
        nc=size(strike)
        if (nc<1 .or. nc>256 .or. size(side)/=nc) return
        if (any(side/=qf_put .and. side/=qf_call)) return
        if (.not. ieee_is_finite(spot) .or. .not. all(ieee_is_finite(strike))) return
        if (min(spot,minval(strike))<1.e-12_dp .or. max(spot,maxval(strike))>1.e12_dp) return
        if (steps<1 .or. steps>16384 .or. training<0 .or. training>2000000 .or. pricing<2 .or. pricing>2000000) return
        t=model%forward_time
        if (.not. ieee_is_finite(t)) return
        if (.not. ieee_is_finite(model%dividend_yield)) return
        if (abs(model%dividend_yield)>2) return
        if (t<1.e-10_dp .or. t>50) return
        market=model
        if (present(rate_path)) then
            call prepare_mc_curve(rate_path,t,model%risk_free,rates,market%risk_free,ok)
            if (.not. ok) return
        end if
        if (present(yield_path)) then
            call prepare_mc_curve(yield_path,t,model%dividend_yield,yields,market%dividend_yield,ok)
            if (.not. ok) return
        end if
        curved=allocated(rates) .or. allocated(yields)
        call exercise_event_grid(schedule,t,tau,status,dates)
        if (status/=qf_ok) return
        zero=any(dates==0)
        dates=pack(dates,dates>0)
        n=size(dates)
        if (n>256) return
        call cash_event_grid(dividends,t,1._dp,cash_tau,amounts,status,cash_times, &
            allow_at_maturity=.true.,include_zero=present(portfolio))
        if (status/=qf_ok) return
        if (n==0 .and. .not. zero .and. size(amounts)==0 .and. .not. curved .and. .not. present(portfolio)) then
            call hybrid_hw_european_strip(side,spot,strike,market,pricing,steps,seed,eu)
            do c=1,nc
                if (eu(c)%status==qf_ok) then
                    out(c)=hybrid_hw_bermudan_result(eu(c)%price,eu(c)%price,eu(c)%standard_error, &
                        0._dp,0._dp,0._dp,qf_ok,steps)
                else
                    out(c)%status=eu(c)%status
                end if
            end do
            return
        end if
        need_train=n>0 .or. zero
        if (need_train .and. training<32) return
        ntrain=merge(training,0,need_train)
        before=.false.
        before_t=.false.
        if (present(exercise_before_cash)) before=exercise_before_cash
        if (present(expiry_before_cash)) before_t=expiry_before_cash
        total=int(ntrain,int64)+pricing
        obs=(n+1)*total
        if (obs>4000000_int64 .or. obs*nc>180000000_int64) return
        exercise_dates=[dates,t]
        call merge_cash_decisions(exercise_dates,cash_times,amounts,nodes,jumps,decision)
        allocate(times(steps+size(nodes)+1),cash_steps(steps+size(nodes)),keep(n+1), &
            yield_df(n),pre_ex(n+1),past_last_cash(n))
        cash_steps=0
        times(1)=0
        nt=1
        dt=t/steps
        do i=1,size(nodes)
            from=times(nt)
            finish=nodes(i)
            steps_here=max(1,ceiling((finish-from)/dt-32*epsilon(1._dp)*steps))
            do j=1,steps_here-1
                times(nt+j)=from+(finish-from)*j/steps_here
            end do
            nt=nt+steps_here
            times(nt)=finish
            cash_steps(nt-1)=jumps(i)
            which=decision(i)
            if (which==0) cycle
            keep(which)=nt
            pre_ex(which)=merge(before_t,before,which==n+1)
            if (which<=n) then
                yield_df(which)=exp(-market%dividend_yield*(t-finish))
                past_last_cash(which)=.not. any(cash_times>finish .and. amounts>0 .and. (.not. before_t .or. cash_times<t))
            end if
        end do
        if (nt-1>16384 .or. total*(nt-1)>100000000_int64) return
        if (curved) then
            allocate(ri(nt),qi(nt))
            call integrate_mc_curve(times(:nt),market%risk_free,rates,ri)
            call integrate_mc_curve(times(:nt),market%dividend_yield,yields,qi)
            yield_df=exp(-(qi(nt)-qi(keep(:n))))
        end if
        allocate(tr(n+1,ntrain),pr(n+1,pricing),exercise_tr(n+1,ntrain),exercise_pr(n+1,pricing),stat=status)
        if (status/=0) return
        if (need_train) then
            call hybrid_hw_snapshots(spot,times(:nt),keep,market,seed,0,tr,status,cash_steps(:nt-1),pre_ex,exercise_tr,ri,qi)
            if (status/=qf_ok) then
                out%status=status
                return
            end if
        end if
        call hybrid_hw_snapshots(spot,times(:nt),keep,market,seed,ntrain,pr,status,cash_steps(:nt-1),pre_ex,exercise_pr,ri,qi)
        if (status/=qf_ok) then
            out%status=status
            return
        end if
        put_df=exp(-market%risk_free*t)
        if (curved) put_df=exp(-ri(nt))
        do c=1,nc
            if (present(portfolio)) then
                call evaluate_policy(side(c),spot,strike(c),tr,pr,exercise_tr,exercise_pr,yield_df, &
                    put_df,past_last_cash,zero,nt-1,out(c),quantity(c),portfolio)
            else
                call evaluate_policy(side(c),spot,strike(c),tr,pr,exercise_tr,exercise_pr,yield_df, &
                    put_df,past_last_cash,zero,nt-1,out(c))
            end if
        end do
    end subroutine evaluate_strip

    pure subroutine evaluate_policy(side,spot,strike,tr,pr,exercise_tr,exercise_pr,yield_df,put_df, &
        past_last_cash,zero,steps,out,quantity,portfolio,bond_slope,bond_constant,control,control_mean,beta,remaining_stddev)
        integer, intent(in) :: side,steps
        real(dp), intent(in) :: spot,strike,exercise_tr(:,:),exercise_pr(:,:),yield_df(:),put_df
        type(hybrid_hw_state), intent(in) :: tr(:,:),pr(:,:)
        logical, intent(in) :: past_last_cash(:),zero
        type(hybrid_hw_bermudan_result), intent(out) :: out
        real(dp), optional, intent(in) :: quantity,bond_slope(:),bond_constant(:)
        real(dp), optional, intent(inout) :: portfolio(:),control(:)
        real(dp), optional, intent(in) :: control_mean,beta,remaining_stddev(:)
        type(continuation_policy) :: policy(size(yield_df))
        real(dp) :: cf(size(tr,2)),immediate(size(tr,2)),slope(size(yield_df)),constant(size(yield_df))
        logical :: itm(size(tr,2)),exercise_now
        integer :: n,ntrain,pricing,i,l,early
        real(dp) :: intrinsic,pv,epv,cv,xm,em,dm,m2,d2,diff,d,weighted_bond,log_bond
        real(dp) :: log_bond_constant(size(yield_df))
        n=size(yield_df)
        ntrain=size(tr,2)
        pricing=size(pr,2)
        slope=0
        constant=0
        if (present(bond_slope)) slope=bond_slope
        if (present(bond_constant)) constant=bond_constant
        if (present(remaining_stddev)) log_bond_constant=log(put_df)+constant
        intrinsic=max(0._dp,side*(spot-strike))
        cf=discounted_payoff(tr(n+1,:),exercise_tr(n+1,:),side,strike)
        do i=n,1,-1
            immediate=discounted_payoff(tr(i,:),exercise_tr(i,:),side,strike)
            itm=immediate>0
            policy(i)=continuation_policy()
            if (count(itm)>=32) then
                policy(i)=fit_policy(pack(tr(i,:),itm),pack(cf,itm))
                where (should_exercise(tr(i,:),exercise_tr(i,:),side,strike,yield_df(i), &
                    put_df,past_last_cash(i),policy(i),slope(i),constant(i)))
                    cf=immediate
                end where
            end if
        end do
        exercise_now=.false.
        if (zero) exercise_now=intrinsic>sum(cf)/ntrain
        early=0
        xm=0
        em=0
        dm=0
        m2=0
        d2=0
        pricing_paths: do l=1,pricing
            epv=discounted_payoff(pr(n+1,l),exercise_pr(n+1,l),side,strike)
            pv=epv
            cv=epv
            if (exercise_now) then
                pv=intrinsic
                if (present(remaining_stddev)) cv=control_mean
                early=early+1
            else
                do i=1,n
                    if (.not. should_exercise(pr(i,l),exercise_pr(i,l),side,strike,yield_df(i), &
                        put_df,past_last_cash(i),policy(i),slope(i),constant(i))) cycle
                    pv=discounted_payoff(pr(i,l),exercise_pr(i,l),side,strike)
                    if (present(remaining_stddev)) then
                        ! Current weight times the conditional bond to the leg expiry,
                        ! not to the (possibly later) common simulation horizon.
                        log_bond=log_bond_constant(i)+slope(i)*pr(i,l)%short_rate
                        if (abs(log_bond)>200) exit pricing_paths
                        weighted_bond=exp(log_bond)
                        cv=black_price(side,pr(i,l)%inverse_numeraire*pr(i,l)%spot*yield_df(i)/weighted_bond, &
                            strike,weighted_bond,remaining_stddev(i))
                        if (.not. ieee_is_finite(cv)) exit pricing_paths
                    end if
                    early=early+1
                    exit
                end do
            end if
            if (present(control)) control(l)=control(l)+quantity*cv
            if (present(beta)) then
                pv=pv-beta*(cv-control_mean)
                epv=control_mean
            end if
            if (present(portfolio)) portfolio(l)=portfolio(l)+quantity*pv
            d=pv-xm
            xm=xm+d/l
            m2=m2+d*(pv-xm)
            em=em+(epv-em)/l
            diff=pv-epv
            d=diff-dm
            dm=dm+d/l
            d2=d2+d*(diff-dm)
        end do pricing_paths
        if (l<=pricing) then
            d=ieee_value(0._dp,ieee_quiet_nan)
            out=hybrid_hw_bermudan_result(d,d,d,d,d,d,qf_invalid,steps)
            return
        end if
        d=real(pricing,dp)*(pricing-1)
        out=hybrid_hw_bermudan_result(xm,em,sqrt(max(0._dp,m2)/d),dm,sqrt(max(0._dp,d2)/d), &
            real(early,dp)/pricing,qf_ok,steps)
    end subroutine evaluate_policy

    pure function hybrid_hw_bermudan_scenarios(side,spot,strike,quantity,model,schedule,scenarios, &
        training,pricing,steps,seed,cash_times,cash_amounts,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:),training,pricing,steps,seed
        real(dp), intent(in) :: spot,strike(:),quantity(:)
        type(hybrid_hw_model), intent(in) :: model
        type(exercise_schedule), intent(in) :: schedule
        type(hybrid_hw_carry_scenario), intent(in) :: scenarios(:)
        ! One column per scenario, including the baseline (column 1).
        real(dp), intent(in), optional :: cash_times(:),cash_amounts(:,:)
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(hybrid_hw_scenario_result) :: out(size(scenarios))
        type(cash_dividends), allocatable :: cash
        real(dp), allocatable :: base(:),values(:)
        type(hybrid_hw_model) :: stressed
        real(dp) :: nan,scenario_spot
        logical :: ok
        integer :: ns,nc,i,status
        ns=size(scenarios)
        nc=size(strike)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        call init_scenarios(out,nan)
        if (ns<1 .or. ns>64 .or. nc<1 .or. nc>256 .or. size(quantity)/=nc) return
        if (.not. all(ieee_is_finite(quantity))) return
        if (any(abs(quantity)>1.e12_dp)) return
        if (training<0 .or. training>2000000 .or. pricing<2 .or. pricing>2000000 .or. steps<1 .or. steps>16384) return
        if (int(ns,int64)*(training+pricing)*steps>200000000_int64) return
        if (present(cash_times) .neqv. present(cash_amounts)) return
        if (present(cash_times)) then
            if (any(shape(cash_amounts)/=[size(cash_times),ns])) return
        end if
        allocate(base(pricing),values(pricing),stat=status)
        if (status/=0) return
        do i=1,ns
            call apply_equity_shock(spot,model,scenarios(i)%equity_shock,scenario_spot,stressed,ok)
            if (.not. ok) cycle
            if (present(cash_times)) then
                if (.not. allocated(cash)) allocate(cash)
                call make_cash_dividends(cash_times,cash_amounts(:,i),cash,status)
                if (status/=qf_ok) cycle
            end if
            allocate(out(i)%legs(nc),out(i)%leg_pnl(nc))
            out(i)%leg_pnl=nan
            call evaluate_strip(side,scenario_spot,strike,stressed,schedule,training,pricing,steps,seed,cash, &
                exercise_before_cash,expiry_before_cash,scenarios(i)%rate_path,scenarios(i)%yield_path, &
                out(i)%legs,quantity,values)
            out(i)%status=out(i)%legs(1)%status
            if (out(i)%status/=qf_ok) cycle
            out(i)%simulation_steps=out(i)%legs(1)%simulation_steps
            call sample_summary(values,out(i)%price,out(i)%standard_error)
            if (i==1) base=values
            if (out(1)%status/=qf_ok) cycle
            out(i)%leg_pnl=quantity*(out(i)%legs%price-out(1)%legs%price)
            values=values-base
            call sample_summary(values,out(i)%pnl,out(i)%paired_error)
        end do
    end function hybrid_hw_bermudan_scenarios

    pure function hybrid_hw_bermudan_dated_scenarios(side,spot,strike,quantity,model,asof,expiry, &
        rate_curves,yield_curves,exercise_days,training,pricing,steps,seed, &
        cash_days,cash_amounts,exercise_before_cash,expiry_before_cash,equity_shocks) result(out)
        integer, intent(in) :: side(:),asof,expiry,exercise_days(:),training,pricing,steps,seed
        real(dp), intent(in) :: spot,strike(:),quantity(:)
        type(hybrid_hw_model), intent(in) :: model
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        type(hybrid_hw_scenario_result) :: out(size(rate_curves))
        type(hybrid_hw_carry_scenario), allocatable :: scenarios(:)
        type(exercise_schedule) :: schedule
        type(hybrid_hw_model) :: market
        real(dp), allocatable :: cash_times(:)
        integer, allocatable :: curve_status(:)
        integer :: i,n,status
        call init_scenarios(out,ieee_value(0._dp,ieee_quiet_nan))
        n=size(rate_curves)
        if (n<1 .or. n>64 .or. size(yield_curves)/=n) return
        if (present(equity_shocks)) then
            if (size(equity_shocks)/=n) return
        end if
        if (.not. valid_day(asof) .or. .not. valid_day(expiry) .or. expiry<=asof) return
        if (.not. all(valid_day(exercise_days))) return
        if (any(exercise_days<asof) .or. any(exercise_days>=expiry)) return
        if (present(cash_days) .neqv. present(cash_amounts)) return
        if (present(cash_days)) then
            if (.not. all(valid_day(cash_days))) return
            if (any(cash_days<=asof) .or. any(cash_days>expiry)) return
            if (any(shape(cash_amounts)/=[size(cash_days),n])) return
            cash_times=actual_365_fixed(asof,cash_days)
        end if
        call make_exercise_schedule(actual_365_fixed(asof,exercise_days),schedule,status)
        if (status/=qf_ok) return
        allocate(scenarios(n),curve_status(n))
        do i=1,n
            if (present(equity_shocks)) scenarios(i)%equity_shock=equity_shocks(i)
            allocate(scenarios(i)%rate_path,scenarios(i)%yield_path)
            if (curve_valuation_day(rate_curves(i))/=asof .or. curve_valuation_day(yield_curves(i))/=asof) then
                curve_status(i)=curve_valuation_mismatch
                cycle
            end if
            call discount_forward_path(rate_curves(i),expiry,scenarios(i)%rate_path,curve_status(i))
            if (curve_status(i)/=qf_ok) cycle
            call discount_forward_path(yield_curves(i),expiry,scenarios(i)%yield_path,curve_status(i))
        end do
        market=model
        market%forward_time=actual_365_fixed(asof,expiry)
        ! All scenarios supply both carry paths; the model's flat carry is unused.
        market%risk_free=0
        market%dividend_yield=0
        out=hybrid_hw_bermudan_scenarios(side,spot,strike,quantity,market,schedule,scenarios,training,pricing, &
            steps,seed,cash_times,cash_amounts,exercise_before_cash,expiry_before_cash)
        where (curve_status/=qf_ok) out%status=curve_status
    end function hybrid_hw_bermudan_dated_scenarios

    pure function hybrid_hw_calendar_scenarios(legs,spot,model,scenarios,training,pricing,steps,seed, &
        cash_times,cash_amounts) result(out)
        type(hybrid_hw_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        type(hybrid_hw_carry_scenario), intent(in) :: scenarios(:)
        integer, intent(in) :: training,pricing,steps,seed
        real(dp), intent(in), optional :: cash_times(:),cash_amounts(:,:)
        type(hybrid_hw_scenario_result) :: out(size(scenarios))
        call calendar_scenarios_core(legs,spot,model,scenarios,training,pricing,steps,seed,cash_times,cash_amounts,out)
    end function hybrid_hw_calendar_scenarios

    pure subroutine calendar_scenarios_core(legs,spot,model,scenarios,training,pricing,steps,seed, &
        cash_times,cash_amounts,out,samples,control_mask,controls,control_means,beta,pricing_offset,stopping)
        type(hybrid_hw_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        type(hybrid_hw_carry_scenario), intent(in) :: scenarios(:)
        integer, intent(in) :: training,pricing,steps,seed
        real(dp), intent(in), optional :: cash_times(:),cash_amounts(:,:)
        type(hybrid_hw_scenario_result), intent(out) :: out(size(scenarios))
        real(dp), intent(out), optional :: samples(:,:),controls(:,:)
        logical, intent(in), optional :: control_mask(:)
        real(dp), intent(in), optional :: control_means(:,:),beta
        integer, intent(in), optional :: pricing_offset
        logical, intent(in), optional :: stopping
        type(calendar_events), allocatable :: events(:)
        type(hybrid_hw_model) :: market,stressed
        type(cash_dividends) :: cash
        real(dp), allocatable :: base(:),values(:),times(:),drops(:),tau(:),dates(:),amount(:)
        real(dp) :: nan,horizon,dt,from,finish,nodes(4096),scenario_spot
        integer, allocatable :: keep(:),cash_index(:)
        integer :: ns,nc,n,i,j,c,nn,nt,k,nsub,stat,ntrain,ncash,total_dates,offset
        logical :: train_needed,ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        call init_scenarios(out,nan)
        ns=size(scenarios)
        if (present(samples)) then
            if (any(shape(samples)/=[pricing,ns])) return
        end if
        nc=size(legs)
        offset=0
        if (present(pricing_offset)) offset=pricing_offset
        if (present(control_mask)) then
            if (size(control_mask)/=nc) return
        end if
        if (present(controls)) then
            if (.not. present(control_mask) .or. .not. present(control_means)) return
            if (any(shape(controls)/=[pricing,ns])) return
        end if
        if (present(control_means)) then
            if (.not. present(control_mask)) return
            if (.not. (present(beta) .or. present(controls))) return
            if (any(shape(control_means)/=[nc,ns])) return
        end if
        if (ns<1 .or. ns>64 .or. nc<1 .or. nc>256) return
        if (.not. all(ieee_is_finite(legs%expiry)) .or. .not. all(ieee_is_finite(legs%strike))) return
        if (.not. all(ieee_is_finite(legs%quantity)) .or. .not. ieee_is_finite(spot)) return
        if (any(legs%side/=qf_call .and. legs%side/=qf_put)) return
        if (min(spot,minval(legs%strike))<1.e-12_dp .or. max(spot,maxval(legs%strike))>1.e12_dp) return
        if (any(abs(legs%quantity)>1.e12_dp)) return
        if (minval(legs%expiry)<1.e-10_dp .or. maxval(legs%expiry)>50) return
        if (training<0 .or. training>2000000 .or. pricing<2 .or. pricing>2000000 .or. steps<1 .or. steps>16384) return
        horizon=maxval(legs%expiry)
        market=model
        market%forward_time=horizon
        nn=0
        total_dates=0
        train_needed=.false.
        ok=.true.
        allocate(events(nc))
        do c=1,nc
            call exercise_event_grid(legs(c)%schedule,legs(c)%expiry,tau,stat,dates)
            if (stat/=qf_ok) return
            if (size(tau)>256) return
            events(c)%exercise_now_possible=any(dates==0)
            if (size(dates)>0) train_needed=.true.
            dates=pack(dates,dates>0)
            n=size(dates)
            total_dates=total_dates+n+1
            do i=1,n
                call insert_event(nodes,nn,dates(i),ok)
            end do
            call insert_event(nodes,nn,legs(c)%expiry,ok)
        end do
        if (train_needed .and. training<32) return
        ntrain=merge(training,0,train_needed)
        ncash=0
        if (present(cash_times) .neqv. present(cash_amounts)) return
        if (present(cash_times)) then
            ncash=size(cash_times)
            if (any(shape(cash_amounts)/=[ncash,ns])) return
            ! Validate common dates independently of possibly invalid columns.
            call make_cash_dividends(cash_times,spread(0._dp,1,ncash),cash,stat)
            if (stat/=qf_ok) return
            if (any(cash_times>horizon)) return
            do i=1,ncash
                call insert_event(nodes,nn,cash_times(i),ok)
            end do
        end if
        if (.not. ok) return
        if (nodes(1)<=16*epsilon(horizon)*horizon) return
        if (any(nodes(2:nn)-nodes(:nn-1)<=16*epsilon(horizon)*horizon)) return
        if (int(nn,int64)*(ntrain+pricing)>4000000_int64) return
        if (int(total_dates,int64)*(ntrain+pricing)>180000000_int64) return
        allocate(times(steps+nn+1),keep(nn),cash_index(ncash))
        nt=1
        times(1)=0
        dt=horizon/steps
        do i=1,nn
            from=times(nt)
            finish=nodes(i)
            nsub=max(1,ceiling((finish-from)/dt-32*epsilon(1._dp)*steps))
            do j=1,nsub-1
                times(nt+j)=from+(finish-from)*j/nsub
            end do
            nt=nt+nsub
            times(nt)=finish
            keep(i)=nt
        end do
        if (nt-1>16384 .or. int(ntrain+pricing,int64)*(nt-1)>100000000_int64) return
        if (int(ns,int64)*(ntrain+pricing)*(nt-1)>200000000_int64) return
        do i=1,ncash
            cash_index(i)=keep(findloc(nodes(:nn),cash_times(i),dim=1))-1
        end do
        do c=1,nc
            call exercise_event_grid(legs(c)%schedule,legs(c)%expiry,tau,stat,dates)
            dates=[pack(dates,dates>0),legs(c)%expiry]
            events(c)%nodes=[(findloc(nodes(:nn),dates(k),dim=1),k=1,size(dates))]
        end do
        allocate(base(pricing),values(pricing),drops(nt-1),stat=stat)
        if (stat/=0) return
        do i=1,ns
            call apply_equity_shock(spot,market,scenarios(i)%equity_shock,scenario_spot,stressed,ok)
            if (.not. ok) cycle
            if (present(controls) .or. present(control_means)) then
                if (.not. hybrid_hw_bsm_grid_exact(times(:nt),stressed)) cycle
            end if
            drops=0
            if (ncash>0) then
                amount=cash_amounts(:,i)
                if (.not. all(ieee_is_finite(amount))) cycle
                if (any(amount<0) .or. any(amount>1.e100_dp)) cycle
                drops(cash_index)=amount
            end if
            allocate(out(i)%legs(nc),out(i)%leg_pnl(nc))
            out(i)%leg_pnl=nan
            if (present(controls)) then
                call evaluate_calendar(legs,events,scenario_spot,stressed,scenarios(i),times(:nt),keep,drops,ntrain, &
                    pricing,seed,out(i)%legs,values,stat,offset,control_mask,controls(:,i), &
                    control_means=control_means(:,i),stopping=stopping)
            else if (present(control_means)) then
                call evaluate_calendar(legs,events,scenario_spot,stressed,scenarios(i),times(:nt),keep,drops,ntrain, &
                    pricing,seed,out(i)%legs,values,stat,offset,control_mask, &
                    control_means=control_means(:,i),beta=beta,stopping=stopping)
            else
                call evaluate_calendar(legs,events,scenario_spot,stressed,scenarios(i),times(:nt),keep,drops,ntrain, &
                    pricing,seed,out(i)%legs,values,stat,offset)
            end if
            out(i)%status=stat
            if (stat/=qf_ok) cycle
            if (present(samples)) samples(:,i)=values
            out(i)%simulation_steps=nt-1
            call sample_summary(values,out(i)%price,out(i)%standard_error)
            if (i==1) base=values
            if (out(1)%status/=qf_ok) cycle
            out(i)%leg_pnl=legs%quantity*(out(i)%legs%price-out(1)%legs%price)
            values=values-base
            call sample_summary(values,out(i)%pnl,out(i)%paired_error)
        end do
    end subroutine calendar_scenarios_core

    pure subroutine insert_event(nodes,n,t,ok)
        real(dp), intent(inout) :: nodes(:)
        integer, intent(inout) :: n
        real(dp), intent(in) :: t
        logical, intent(inout) :: ok
        integer :: i
        if (.not. ok) return
        do i=1,n
            if (nodes(i)==t) return
            if (nodes(i)>t) exit
        end do
        if (n>=size(nodes)) then
            ok=.false.
            return
        end if
        nodes(i+1:n+1)=nodes(i:n)
        nodes(i)=t
        n=n+1
    end subroutine insert_event

    pure subroutine evaluate_calendar(legs,events,spot,model,scenario,times,keep,drops,ntrain,pricing,seed, &
        out,portfolio,status,pricing_offset,control_mask,control,control_means,beta,stopping)
        type(hybrid_hw_calendar_leg), intent(in) :: legs(:)
        type(calendar_events), intent(in) :: events(:)
        real(dp), intent(in) :: spot,times(:),drops(:)
        type(hybrid_hw_model), intent(in) :: model
        type(hybrid_hw_carry_scenario), intent(in) :: scenario
        integer, intent(in) :: keep(:),ntrain,pricing,seed
        type(hybrid_hw_bermudan_result), intent(out) :: out(:)
        real(dp), intent(out) :: portfolio(:)
        integer, intent(out) :: status
        integer, intent(in) :: pricing_offset
        logical, optional, intent(in) :: control_mask(:)
        real(dp), optional, intent(out) :: control(:)
        real(dp), optional, intent(in) :: control_means(:),beta
        logical, optional, intent(in) :: stopping
        type(hybrid_hw_model) :: market
        type(bsm_hw_parameters) :: bsm
        type(bsm_hw_result) :: variance
        type(forward_path), allocatable :: rates,yields
        type(hybrid_hw_state), allocatable :: tr(:,:),pr(:,:)
        real(dp), allocatable :: pre_tr(:,:),pre_pr(:,:),ex_tr(:,:),ex_pr(:,:),ri(:),qi(:)
        real(dp), allocatable :: ydf(:),slope(:),constant(:),remaining_stddev(:)
        logical, allocatable :: pre(:),past(:)
        integer, allocatable :: ix(:)
        integer :: c,i,n,nn,last,at,stat
        logical :: ok,curved,capture,adjust,stop_control
        real(dp) :: nan,df,horizon
        nan=ieee_value(0._dp,ieee_quiet_nan)
        status=qf_invalid
        out=hybrid_hw_bermudan_result(nan,nan,nan,nan,nan,nan,status,0)
        portfolio=0
        if (present(control)) control=0
        market=model
        horizon=model%forward_time
        if (.not. ieee_is_finite(market%risk_free) .and. .not. allocated(scenario%rate_path)) return
        call prepare_mc_curve(scenario%rate_path,horizon,model%risk_free,rates,market%risk_free,ok)
        if (.not. ok) return
        if (.not. ieee_is_finite(market%dividend_yield) .and. .not. allocated(scenario%yield_path)) return
        call prepare_mc_curve(scenario%yield_path,horizon,model%dividend_yield,yields,market%dividend_yield,ok)
        if (.not. ok) return
        curved=allocated(rates) .or. allocated(yields)
        nn=size(keep)
        allocate(tr(nn,ntrain),pr(nn,pricing),pre_tr(nn,ntrain),pre_pr(nn,pricing),pre(nn),stat=stat)
        if (stat/=0) return
        pre=.true.
        if (curved) then
            allocate(ri(size(times)),qi(size(times)))
            call integrate_mc_curve(times,market%risk_free,rates,ri)
            call integrate_mc_curve(times,market%dividend_yield,yields,qi)
        end if
        if (ntrain>0) then
            call hybrid_hw_snapshots(spot,times,keep,market,seed,0,tr,status,drops,pre,pre_tr,ri,qi)
            if (status/=qf_ok) then
                out%status=status
                return
            end if
        end if
        call hybrid_hw_snapshots(spot,times,keep,market,seed,ntrain+pricing_offset,pr,status,drops,pre,pre_pr,ri,qi)
        if (status/=qf_ok) then
            out%status=status
            return
        end if
        stop_control=.false.
        if (present(stopping)) stop_control=stopping
        if (stop_control) bsm=bsm_hw_parameters(sqrt(market%equity%v0),market%rates%mean_reversion, &
            market%rates%rate_vol,market%stock_rate_correlation)
        do c=1,size(legs)
            ix=events(c)%nodes
            n=size(ix)-1
            last=keep(ix(n+1))
            allocate(ydf(n),past(n),slope(n),constant(n))
            df=exp(-market%risk_free*times(last))
            if (curved) df=exp(-ri(last))
            ex_tr=tr(ix,:)%spot
            ex_pr=pr(ix,:)%spot
            if (legs(c)%exercise_before_cash) then
                ex_tr(:n,:)=pre_tr(ix(:n),:)
                ex_pr(:n,:)=pre_pr(ix(:n),:)
            end if
            if (legs(c)%expiry_before_cash) then
                ex_tr(n+1,:)=pre_tr(ix(n+1),:)
                ex_pr(n+1,:)=pre_pr(ix(n+1),:)
            end if
            do i=1,n
                at=keep(ix(i))
                ydf(i)=exp(-market%dividend_yield*(times(last)-times(at)))
                if (curved) ydf(i)=exp(-(qi(last)-qi(at)))
                ! A payoff fixed before the expiry-day drop never sees it.
                past(i)=.not. any(drops(at:last-1-merge(1,0,legs(c)%expiry_before_cash))>0)
                call hybrid_hw_bond_ratio(times(at),times(last),market,slope(i),constant(i))
            end do
            capture=.false.
            adjust=.false.
            if (present(control_mask)) then
                capture=control_mask(c) .and. present(control)
                adjust=control_mask(c) .and. present(beta)
            end if
            if (stop_control .and. (capture .or. adjust)) then
                if (.not. present(control_means)) then
                    status=qf_invalid
                    return
                end if
                allocate(remaining_stddev(n))
                do i=1,n
                    at=keep(ix(i))
                    variance=bsm_hw_discount_price(qf_put,1._dp,1._dp,times(last)-times(at),1._dp,1._dp,bsm)
                    if (variance%status/=qf_ok) then
                        status=qf_invalid
                        return
                    end if
                    remaining_stddev(i)=sqrt(variance%total_variance)
                end do
            end if
            if (capture .and. stop_control) then
                call evaluate_policy(legs(c)%side,spot,legs(c)%strike,tr(ix,:),pr(ix,:),ex_tr,ex_pr,ydf,df,past, &
                    events(c)%exercise_now_possible,size(drops),out(c),legs(c)%quantity,portfolio,slope,constant, &
                    control=control,control_mean=control_means(c),remaining_stddev=remaining_stddev)
            else if (capture) then
                call evaluate_policy(legs(c)%side,spot,legs(c)%strike,tr(ix,:),pr(ix,:),ex_tr,ex_pr,ydf,df,past, &
                    events(c)%exercise_now_possible,size(drops),out(c),legs(c)%quantity,portfolio,slope,constant,control=control)
            else if (adjust) then
                call evaluate_policy(legs(c)%side,spot,legs(c)%strike,tr(ix,:),pr(ix,:),ex_tr,ex_pr,ydf,df,past, &
                    events(c)%exercise_now_possible,size(drops),out(c),legs(c)%quantity,portfolio,slope,constant, &
                    control_mean=control_means(c),beta=beta,remaining_stddev=remaining_stddev)
            else
                call evaluate_policy(legs(c)%side,spot,legs(c)%strike,tr(ix,:),pr(ix,:),ex_tr,ex_pr,ydf,df,past, &
                    events(c)%exercise_now_possible,size(drops),out(c),legs(c)%quantity,portfolio,slope,constant)
            end if
            if (out(c)%status/=qf_ok) then
                status=out(c)%status
                return
            end if
            if (allocated(remaining_stddev)) deallocate(remaining_stddev)
            deallocate(ydf,past,slope,constant)
        end do
    end subroutine evaluate_calendar

    pure function hybrid_hw_dated_calendar_scenarios(legs,spot,model,asof,rate_curves,yield_curves, &
        training,pricing,steps,seed,cash_days,cash_amounts,equity_shocks) result(out)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof,training,pricing,steps,seed
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        type(hybrid_hw_scenario_result) :: out(size(rate_curves))
        call dated_calendar_core(legs,spot,model,asof,rate_curves,yield_curves,training,pricing,steps,seed, &
            cash_days,cash_amounts,equity_shocks,out)
    end function hybrid_hw_dated_calendar_scenarios

    pure subroutine dated_calendar_core(legs,spot,model,asof,rate_curves,yield_curves, &
        training,pricing,steps,seed,cash_days,cash_amounts,equity_shocks,out,samples, &
        control_mask,controls,control_means,beta,pricing_offset,stopping)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof,training,pricing,steps,seed
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        type(hybrid_hw_scenario_result), intent(out) :: out(size(rate_curves))
        real(dp), intent(out), optional :: samples(:,:),controls(:,:)
        logical, intent(in), optional :: control_mask(:)
        real(dp), intent(in), optional :: control_means(:,:),beta
        integer, intent(in), optional :: pricing_offset
        logical, intent(in), optional :: stopping
        type(hybrid_hw_calendar_leg), allocatable :: year_legs(:)
        type(hybrid_hw_carry_scenario), allocatable :: scenarios(:)
        type(hybrid_hw_model) :: market
        real(dp), allocatable :: dates(:),cash_times(:)
        integer, allocatable :: curve_status(:)
        integer :: i,n,horizon,status
        call init_scenarios(out,ieee_value(0._dp,ieee_quiet_nan))
        n=size(rate_curves)
        if (n<1 .or. n>64 .or. size(yield_curves)/=n) return
        if (present(equity_shocks)) then
            if (size(equity_shocks)/=n) return
        end if
        if (size(legs)<1 .or. size(legs)>256 .or. .not. valid_day(asof)) return
        if (.not. all(valid_day(legs%expiry)) .or. any(legs%expiry<=asof)) return
        horizon=maxval(legs%expiry)
        if (present(cash_days) .neqv. present(cash_amounts)) return
        if (present(cash_days)) then
            if (.not. all(valid_day(cash_days)) .or. any(cash_days<=asof) .or. any(cash_days>horizon)) return
            if (any(shape(cash_amounts)/=[size(cash_days),n])) return
            cash_times=actual_365_fixed(asof,cash_days)
        end if
        allocate(year_legs(size(legs)),scenarios(n),curve_status(n))
        do i=1,size(legs)
            if (allocated(dates)) deallocate(dates)
            if (allocated(legs(i)%exercise_days)) then
                if (.not. all(valid_day(legs(i)%exercise_days))) return
                if (any(legs(i)%exercise_days<asof) .or. any(legs(i)%exercise_days>=legs(i)%expiry)) return
                dates=actual_365_fixed(asof,legs(i)%exercise_days)
            else
                allocate(dates(0))
            end if
            call make_exercise_schedule(dates,year_legs(i)%schedule,status)
            if (status/=qf_ok) return
            year_legs(i)%side=legs(i)%side
            year_legs(i)%strike=legs(i)%strike
            year_legs(i)%quantity=legs(i)%quantity
            year_legs(i)%expiry=actual_365_fixed(asof,legs(i)%expiry)
            year_legs(i)%exercise_before_cash=legs(i)%exercise_before_cash
            year_legs(i)%expiry_before_cash=legs(i)%expiry_before_cash
        end do
        market=model
        market%risk_free=0
        market%dividend_yield=0
        do i=1,n
            if (present(equity_shocks)) scenarios(i)%equity_shock=equity_shocks(i)
            allocate(scenarios(i)%rate_path,scenarios(i)%yield_path)
            if (curve_valuation_day(rate_curves(i))/=asof .or. curve_valuation_day(yield_curves(i))/=asof) then
                curve_status(i)=curve_valuation_mismatch
                cycle
            end if
            call discount_forward_path(rate_curves(i),horizon,scenarios(i)%rate_path,curve_status(i))
            if (curve_status(i)/=qf_ok) cycle
            call discount_forward_path(yield_curves(i),horizon,scenarios(i)%yield_path,curve_status(i))
        end do
        call calendar_scenarios_core(year_legs,spot,market,scenarios,training,pricing,steps,seed, &
            cash_times,cash_amounts,out,samples,control_mask,controls,control_means,beta,pricing_offset,stopping)
        where (curve_status/=qf_ok) out%status=curve_status
    end subroutine dated_calendar_core

    pure subroutine hybrid_hw_dated_calendar_cv(legs,spot,model,asof,rate_curves,yield_curves,training,pricing,steps, &
        seed,out,used,beta,pilot_count,cash_days,cash_amounts,equity_shocks,stopping,diagnostics)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof,training,pricing,steps,seed
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        type(hybrid_hw_scenario_result), intent(out) :: out(size(rate_curves))
        logical, intent(out) :: used(size(legs))
        real(dp), intent(out) :: beta
        integer, intent(out) :: pilot_count
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        logical, intent(in), optional :: stopping
        type(hybrid_hw_cv_diagnostic), intent(out), optional :: diagnostics(size(rate_curves))
        type(hybrid_hw_scenario_result), allocatable :: pilot(:)
        type(hybrid_hw_dated_calendar_leg), allocatable :: shadows(:)
        type(hybrid_hw_bsm_scenario), allocatable :: exact(:)
        real(dp), allocatable :: values(:,:),controls(:,:),means(:,:)
        logical :: exercise(size(legs))
        integer :: i,j,n,ns,st,count_pilot
        real(dp) :: var,cov,xsum,csum
        logical :: stop_control

        stop_control=.false.
        if (present(stopping)) stop_control=stopping
        if (present(diagnostics)) diagnostics=hybrid_hw_cv_diagnostic()
        n=size(legs)
        ns=size(rate_curves)
        used=.false.
        beta=0
        pilot_count=0
        ! The analytic screen checks constant equity volatility. The pilot
        ! also rejects any clipping of the Gaussian covariance on its grid.
        if (pricing>=512 .and. pricing<=2000000 .and. n>=1 .and. n<=256 .and. ns>=1 .and. ns<=64) then
            shadows=legs
            exercise=.false.
            do j=1,n
                if (allocated(shadows(j)%exercise_days)) then
                    exercise(j)=size(shadows(j)%exercise_days)>0
                    deallocate(shadows(j)%exercise_days)
                end if
            end do
            exact=hybrid_hw_dated_calendar_bsm(shadows,spot,model,asof,rate_curves,yield_curves, &
                cash_days,cash_amounts,equity_shocks)
            if (all(exact%exact_model)) then
                do j=1,n
                    used(j)=legs(j)%quantity/=0 .and. all([(exact(i)%legs(j)%status==qf_ok,i=1,ns)])
                end do
                ! In mixed books use eligible Bermudans' shadow payoffs:
                ! an actual matching European hedge must not cancel the control.
                if (any(used .and. exercise)) used=used .and. exercise
            end if
        end if
        if (any(used)) then
            count_pilot=min(8192,max(256,pricing/8))
            allocate(values(count_pilot,ns),controls(count_pilot,ns),pilot(ns),means(n,ns),stat=st)
            if (st==0) then
                means=0
                do i=1,ns
                    where (used) means(:,i)=exact(i)%legs%unit_price
                end do
                call dated_calendar_core(legs,spot,model,asof,rate_curves,yield_curves,training,count_pilot,steps,seed, &
                    cash_days,cash_amounts,equity_shocks,pilot,values,used,controls,control_means=means,stopping=stop_control)
                if (all(pilot%status==qf_ok)) then
                    pilot_count=count_pilot
                    if (present(diagnostics)) then
                        do i=1,ns
                            call sample_summary(controls(:,i),diagnostics(i)%mean,diagnostics(i)%standard_error)
                            call sample_summary(controls(:,i)-controls(:,1),diagnostics(i)%paired_change, &
                                diagnostics(i)%paired_error)
                            diagnostics(i)%available=.true.
                        end do
                    end if
                    var=0
                    cov=0
                    do i=2,ns
                        call control_moments(values(:,i)-values(:,1),controls(:,i)-controls(:,1),xsum,csum)
                        var=var+xsum
                        cov=cov+csum
                    end do
                    if (var<=tiny(1._dp)) call control_moments(values(:,1),controls(:,1),var,cov)
                    if (var>tiny(1._dp)) beta=max(-4._dp,min(4._dp,cov/max(var,abs(cov)/4)))
                end if
            end if
        end if
        if (beta/=0) then
            call dated_calendar_core(legs,spot,model,asof,rate_curves,yield_curves,training,pricing,steps,seed, &
                cash_days,cash_amounts,equity_shocks,out,control_mask=used,control_means=means,beta=beta, &
                pricing_offset=pilot_count,stopping=stop_control)
            if (.not. stop_control .or. all(out%status==qf_ok)) return
            beta=0
        end if
        used=.false.
        call dated_calendar_core(legs,spot,model,asof,rate_curves,yield_curves,training,pricing,steps,seed, &
            cash_days,cash_amounts,equity_shocks,out)
    end subroutine hybrid_hw_dated_calendar_cv

    pure subroutine control_moments(x,c,var,cov)
        real(dp), intent(in) :: x(:),c(:)
        real(dp), intent(out) :: var,cov
        integer :: i
        real(dp) :: xm,cm,d
        xm=0
        cm=0
        var=0
        cov=0
        do i=1,size(x)
            d=c(i)-cm
            cm=cm+d/i
            xm=xm+(x(i)-xm)/i
            var=var+d*(c(i)-cm)
            cov=cov+d*(x(i)-xm)
        end do
    end subroutine control_moments

    pure subroutine hybrid_hw_dated_calendar_mixed(legs,spot,model,asof,rate_curves,yield_curves,training,pricing,steps, &
        seed,out,engines,cash_days,cash_amounts,equity_shocks)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof,training,pricing,steps,seed
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        type(hybrid_hw_scenario_result), intent(out) :: out(size(rate_curves))
        integer, intent(out) :: engines(size(legs))
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        type(hybrid_hw_bsm_scenario), allocatable :: analytic(:)
        type(hybrid_hw_scenario_result), allocatable :: mc(:)
        type(hybrid_hw_dated_calendar_leg), allocatable :: residual(:)
        type(hybrid_hw_bermudan_result) :: invalid
        real(dp), allocatable :: exact(:),amounts(:,:)
        integer, allocatable :: days(:)
        logical, allocatable :: cash_kept(:)
        integer :: i,j,k,n,ns,horizon,sim_status
        real(dp) :: nan
        logical :: bsm

        n=size(legs)
        ns=size(rate_curves)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        call init_scenarios(out,nan)
        invalid=hybrid_hw_bermudan_result(nan,nan,nan,nan,nan,nan,qf_invalid,0)
        engines=hybrid_engine_mc
        if (n<1 .or. n>256 .or. ns<1 .or. ns>64 .or. size(yield_curves)/=ns) return
        if (.not. valid_day(asof) .or. .not. all(valid_day(legs%expiry)) .or. any(legs%expiry<=asof)) return
        if (present(cash_days) .neqv. present(cash_amounts)) return
        if (present(cash_days)) then
            if (size(cash_days)>max_cash_events .or. any(cash_days<=asof) .or. any(cash_days>maxval(legs%expiry))) return
            if (.not. all(valid_day(cash_days)) .or. any(shape(cash_amounts)/=[size(cash_days),ns])) return
            if (any(cash_days(2:)<=cash_days(:size(cash_days)-1))) return
        end if
        if (present(equity_shocks)) then
            if (size(equity_shocks)/=ns) return
        end if
        analytic=hybrid_hw_dated_calendar_bsm(legs,spot,model,asof,rate_curves,yield_curves, &
            cash_days,cash_amounts,equity_shocks)
        bsm=all(analytic%exact_model)
        if (.not. bsm) analytic=hybrid_hw_dated_calendar_heston(legs,spot,model,asof,rate_curves,yield_curves, &
            cash_days,cash_amounts,equity_shocks)
        ! Fix each route across BASE and every scenario so paired P&L
        ! never combines different estimators for the same leg.
        do j=1,n
            if (all([(analytic(i)%legs(j)%status==qf_ok,i=1,ns)])) &
                engines(j)=merge(hybrid_engine_bsm,hybrid_engine_heston,bsm)
        end do

        if (any(engines==hybrid_engine_mc)) then
            residual=pack(legs,engines==hybrid_engine_mc)
            if (present(cash_days)) then
                horizon=maxval(residual%expiry)
                cash_kept=cash_days<=horizon
                days=pack(cash_days,cash_kept)
                allocate(amounts(size(days),ns))
                do i=1,ns
                    amounts(:,i)=pack(cash_amounts(:,i),cash_kept)
                end do
            end if
            mc=hybrid_hw_dated_calendar_scenarios(residual,spot,model,asof,rate_curves,yield_curves, &
                training,pricing,steps,seed,days,amounts,equity_shocks)
        end if

        allocate(exact(ns))
        exact=0
        do i=1,ns
            allocate(out(i)%legs(n),out(i)%leg_pnl(n))
            out(i)%legs=invalid
            out(i)%leg_pnl=nan
            out(i)%price=0
            out(i)%standard_error=0
            out(i)%status=qf_ok
            sim_status=qf_ok
            if (allocated(mc)) then
                sim_status=mc(i)%status
                if (sim_status==qf_ok) then
                    out(i)%price=mc(i)%price
                    out(i)%standard_error=mc(i)%standard_error
                    out(i)%simulation_steps=mc(i)%simulation_steps
                else if (any(residual%quantity/=0)) then
                    out(i)%status=sim_status
                end if
            end if
            k=0
            do j=1,n
                if (engines(j)==hybrid_engine_mc) then
                    k=k+1
                    out(i)%legs(j)%status=sim_status
                    if (sim_status/=qf_ok) cycle
                    out(i)%legs(j)=mc(i)%legs(k)
                    out(i)%leg_pnl(j)=mc(i)%leg_pnl(k)
                else
                    out(i)%legs(j)%status=qf_ok
                    out(i)%legs(j)%price=analytic(i)%legs(j)%unit_price
                    out(i)%leg_pnl(j)=analytic(i)%legs(j)%pnl
                    exact(i)=exact(i)+analytic(i)%legs(j)%position_value
                end if
            end do
            if (out(i)%status/=qf_ok) then
                out(i)%price=nan
                out(i)%standard_error=nan
                cycle
            end if
            out(i)%price=out(i)%price+exact(i)
            if (out(1)%status/=qf_ok) cycle
            out(i)%pnl=exact(i)-exact(1)
            out(i)%paired_error=0
            if (allocated(mc)) then
                if (any(residual%quantity/=0)) then
                    out(i)%pnl=out(i)%pnl+mc(i)%pnl
                    out(i)%paired_error=mc(i)%paired_error
                end if
            end if
        end do
    end subroutine hybrid_hw_dated_calendar_mixed

    pure function hybrid_hw_dated_calendar_bsm(legs,spot,model,asof,rate_curves,yield_curves,cash_days,cash_amounts, &
        equity_shocks) result(out)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        type(hybrid_hw_bsm_scenario) :: out(size(rate_curves))
        out=dated_calendar_analytic(legs,spot,model,asof,rate_curves,yield_curves,use_heston=.false., &
            cash_days=cash_days,cash_amounts=cash_amounts,equity_shocks=equity_shocks)
    end function hybrid_hw_dated_calendar_bsm

    pure function hybrid_hw_dated_calendar_heston(legs,spot,model,asof,rate_curves,yield_curves,cash_days,cash_amounts, &
        equity_shocks) result(out)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        type(hybrid_hw_bsm_scenario) :: out(size(rate_curves))
        out=dated_calendar_analytic(legs,spot,model,asof,rate_curves,yield_curves,use_heston=.true., &
            cash_days=cash_days,cash_amounts=cash_amounts,equity_shocks=equity_shocks)
    end function hybrid_hw_dated_calendar_heston

    pure function dated_calendar_analytic(legs,spot,model,asof,rate_curves,yield_curves,use_heston, &
        cash_days,cash_amounts, &
        equity_shocks) result(out)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        logical, intent(in) :: use_heston
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof
        type(discount_curve), intent(in) :: rate_curves(:),yield_curves(:)
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:,:)
        type(hybrid_hw_market_shock), intent(in), optional :: equity_shocks(:)
        type(hybrid_hw_bsm_scenario) :: out(size(rate_curves))
        type(hybrid_hw_model) :: stressed
        type(hybrid_hw_market_shock) :: bump
        type(hybrid_hw_bsm_leg) :: invalid
        type(bsm_hw_parameters) :: bsm
        type(bsm_hw_result) :: bsm_price
        type(heston_result) :: heston_price
        type(discount_point) :: rf,dq
        real(dp) :: nan,s,price
        integer :: status
        integer :: i,j,n,ns,day
        logical :: ok,complete,cash_before
        n=size(legs)
        ns=size(rate_curves)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        invalid=hybrid_hw_bsm_leg(nan,nan,nan,qf_invalid)
        out%total=invalid
        out%exact_model=.false.
        if (n<1 .or. n>256 .or. ns<1 .or. ns>64) return
        do i=1,ns
            allocate(out(i)%legs(n))
            out(i)%legs=invalid
        end do
        if (size(yield_curves)/=ns .or. .not. valid_day(asof)) return
        if (.not. all(valid_day(legs%expiry)) .or. any(legs%expiry<=asof)) return
        if (.not. all(ieee_is_finite(legs%quantity)) .or. .not. all(ieee_is_finite(legs%strike))) return
        if (any(abs(legs%quantity)>1.e12_dp) .or. minval(legs%strike)<1.e-12_dp .or. maxval(legs%strike)>1.e12_dp) return
        if (present(equity_shocks)) then
            if (size(equity_shocks)/=ns) return
        end if
        if (present(cash_days) .neqv. present(cash_amounts)) return
        if (present(cash_amounts)) then
            if (any(shape(cash_amounts)/=[size(cash_days),ns])) return
            if (size(cash_days)>max_cash_events .or. any(cash_days<=asof) .or. .not. all(valid_day(cash_days))) return
        end if
        if (.not. all(ieee_is_finite([model%equity%kappa,model%equity%theta,model%equity%sigma]))) return
        if (min(model%equity%kappa,model%equity%theta,model%equity%sigma)<0) return
        do i=1,ns
            if (curve_valuation_day(rate_curves(i))/=asof .or. curve_valuation_day(yield_curves(i))/=asof) then
                out(i)%total%status=curve_valuation_mismatch
                out(i)%legs%status=curve_valuation_mismatch
                cycle
            end if
            bump=hybrid_hw_market_shock()
            if (present(equity_shocks)) bump=equity_shocks(i)
            call apply_equity_shock(spot,model,bump,s,stressed,ok)
            if (.not. ok) cycle
            if (present(cash_amounts)) then
                if (.not. all(ieee_is_finite(cash_amounts(:,i)))) cycle
                if (any(cash_amounts(:,i)<0)) cycle
            end if
            bsm=bsm_hw_parameters(sqrt(stressed%equity%v0),stressed%rates%mean_reversion,stressed%rates%rate_vol, &
                stressed%stock_rate_correlation)
            ! A stochastic or mean-reverting variance is frozen for the reference.
            out(i)%exact_model=stressed%equity%sigma==0 .and. &
                (stressed%equity%kappa==0 .or. stressed%equity%v0==stressed%equity%theta)
            if (use_heston) then
                if (.not. all(ieee_is_finite([stressed%stock_rate_correlation,stressed%rates%rate_vol]))) cycle
                if (abs(stressed%stock_rate_correlation)>1) cycle
                out(i)%exact_model=.true.
            end if
            do j=1,n
                if (allocated(legs(j)%exercise_days)) then
                    if (size(legs(j)%exercise_days)>0) then
                        out(i)%legs(j)%status=bsm_hw_early_exercise
                        cycle
                    end if
                end if
                day=legs(j)%expiry
                if (present(cash_amounts)) then
                    cash_before=any(cash_amounts(:,i)>0 .and. (cash_days<day .or. &
                        (cash_days==day .and. .not. legs(j)%expiry_before_cash)))
                    if (cash_before) then
                        out(i)%legs(j)%status=bsm_hw_cash_dividend
                        cycle
                    end if
                end if
                if (use_heston) then
                    if (stressed%stock_rate_correlation/=0 .and. stressed%rates%rate_vol/=0) then
                        out(i)%legs(j)%status=heston_hw_correlated_rates
                        cycle
                    end if
                    rf=discount_at(rate_curves(i),day)
                    dq=discount_at(yield_curves(i),day)
                    if (rf%status/=qf_ok .or. dq%status/=qf_ok) then
                        out(i)%legs(j)%status=merge(rf%status,dq%status,rf%status/=qf_ok)
                        cycle
                    end if
                    ! Independent rates add Gaussian variance; deterministic carry
                    ! enters only through the two discount factors at this maturity.
                    heston_price=heston_hw_price(legs(j)%side,s,legs(j)%strike,rf%years,rf%zero_rate,dq%zero_rate, &
                        stressed%equity,stressed%rates)
                    status=heston_price%status
                    price=heston_price%price
                else
                    bsm_price=bsm_hw_dated_price(legs(j)%side,s,legs(j)%strike,day,rate_curves(i),yield_curves(i),bsm)
                    status=bsm_price%status
                    price=bsm_price%price
                end if
                out(i)%legs(j)%status=status
                if (status/=qf_ok) cycle
                out(i)%legs(j)%unit_price=price
                out(i)%legs(j)%position_value=legs(j)%quantity*price
                if (out(1)%legs(j)%status==qf_ok) &
                    out(i)%legs(j)%pnl=out(i)%legs(j)%position_value-out(1)%legs(j)%position_value
            end do
            complete=all(out(i)%legs%status==qf_ok .or. legs%quantity==0)
            if (complete) then
                out(i)%total%status=qf_ok
                out(i)%total%position_value=sum(out(i)%legs%position_value,mask=legs%quantity/=0)
                if (out(1)%total%status==qf_ok) &
                    out(i)%total%pnl=out(i)%total%position_value-out(1)%total%position_value
            else
                out(i)%total%status=bsm_hw_incomplete_portfolio
            end if
        end do
    end function dated_calendar_analytic

    pure function hybrid_hw_bsm_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(bsm_hw_early_exercise)
            name='early_exercise_not_analytic'
        case(bsm_hw_cash_dividend)
            name='cash_dividend_not_analytic'
        case(bsm_hw_incomplete_portfolio)
            name='incomplete_portfolio'
        case(heston_hw_correlated_rates)
            name='correlated_rates_not_analytic'
        case default
            name=curve_status_name(status)
        end select
    end function hybrid_hw_bsm_status_name

    pure function hybrid_hw_calendar_greeks(legs,spot,model,training,pricing,steps,seed,spot_bump_pct,vol_bump_points, &
        cash_times,cash_amounts,rate_path,yield_path) result(out)
        type(hybrid_hw_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot,spot_bump_pct,vol_bump_points
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: training,pricing,steps,seed
        real(dp), intent(in), optional :: cash_times(:),cash_amounts(:)
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(hybrid_hw_portfolio_greeks) :: out
        type(hybrid_hw_carry_scenario) :: scenarios(8)
        type(hybrid_hw_market_shock) :: bumps(8)
        type(hybrid_hw_scenario_result) :: prices(8)
        real(dp), allocatable :: samples(:,:),amounts(:,:)
        real(dp) :: widths(2)
        integer :: i,st,statuses(8)
        out=empty_greeks()
        if (pricing<2 .or. pricing>2000000) return
        if (present(cash_times) .neqv. present(cash_amounts)) return
        if (present(cash_amounts)) then
            if (size(cash_times)/=size(cash_amounts) .or. size(cash_amounts)>max_cash_events) return
            amounts=spread(cash_amounts,2,8)
        end if
        call build_greek_bumps(spot,spot_bump_pct,vol_bump_points,bumps,widths)
        if (.not. any(widths>0)) return
        do i=1,8
            scenarios(i)%equity_shock=bumps(i)
            if (present(rate_path)) scenarios(i)%rate_path=rate_path
            if (present(yield_path)) scenarios(i)%yield_path=yield_path
        end do
        allocate(samples(pricing,8),stat=st)
        if (st/=0) return
        call calendar_scenarios_core(legs,spot,model,scenarios,training,pricing,steps,seed,cash_times,amounts,prices,samples)
        statuses=prices%status
        out%delta=summarize_greek(samples(:,:4),statuses(:4),widths(1))
        out%initial_vega=summarize_greek(samples(:,5:),statuses(5:),widths(2))
    end function hybrid_hw_calendar_greeks

    pure function hybrid_hw_dated_calendar_greeks(legs,spot,model,asof,rate_curve,yield_curve,training,pricing,steps,seed, &
        spot_bump_pct,vol_bump_points,cash_days,cash_amounts) result(out)
        type(hybrid_hw_dated_calendar_leg), intent(in) :: legs(:)
        real(dp), intent(in) :: spot,spot_bump_pct,vol_bump_points
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: asof,training,pricing,steps,seed
        type(discount_curve), intent(in) :: rate_curve,yield_curve
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:)
        type(hybrid_hw_portfolio_greeks) :: out
        type(discount_curve) :: rates(8),yields(8)
        type(hybrid_hw_market_shock) :: bumps(8)
        type(hybrid_hw_scenario_result) :: prices(8)
        real(dp), allocatable :: samples(:,:),amounts(:,:)
        real(dp) :: widths(2)
        integer :: st,statuses(8)
        out=empty_greeks()
        if (pricing<2 .or. pricing>2000000) return
        if (present(cash_days) .neqv. present(cash_amounts)) return
        if (present(cash_amounts)) then
            if (size(cash_days)/=size(cash_amounts) .or. size(cash_amounts)>max_cash_events) return
            amounts=spread(cash_amounts,2,8)
        end if
        call build_greek_bumps(spot,spot_bump_pct,vol_bump_points,bumps,widths)
        if (.not. any(widths>0)) return
        rates=rate_curve
        yields=yield_curve
        allocate(samples(pricing,8),stat=st)
        if (st/=0) return
        call dated_calendar_core(legs,spot,model,asof,rates,yields,training,pricing,steps,seed,cash_days,amounts, &
            bumps,prices,samples)
        statuses=prices%status
        out%delta=summarize_greek(samples(:,:4),statuses(:4),widths(1))
        out%initial_vega=summarize_greek(samples(:,5:),statuses(5:),widths(2))
    end function hybrid_hw_dated_calendar_greeks

    pure subroutine build_greek_bumps(spot,spot_pct,vol_points,bumps,widths)
        real(dp), intent(in) :: spot,spot_pct,vol_points
        type(hybrid_hw_market_shock), intent(out) :: bumps(8)
        real(dp), intent(out) :: widths(2)
        real(dp) :: nan
        real(dp), parameter :: multipliers(4)=[-1._dp,1._dp,-.5_dp,.5_dp]
        nan=ieee_value(0._dp,ieee_quiet_nan)
        bumps=hybrid_hw_market_shock()
        widths=0
        bumps(:4)%spot_pct=nan
        bumps(5:)%initial_vol_points=nan
        if (all(ieee_is_finite([spot,spot_pct]))) then
            if (spot>=1.e-12_dp .and. spot<=1.e12_dp .and. spot_pct>=1.e-6_dp .and. spot_pct<100) then
                widths(1)=spot*(spot_pct/100)
                bumps(:4)%spot_pct=multipliers*spot_pct
            end if
        end if
        if (ieee_is_finite(vol_points)) then
            if (vol_points>=1.e-6_dp .and. vol_points<=1000) then
                widths(2)=vol_points
                bumps(5:)%initial_vol_points=multipliers*vol_points
            end if
        end if
    end subroutine build_greek_bumps

    pure function summarize_greek(samples,status,width) result(greek)
        real(dp), intent(in) :: samples(:,:),width
        integer, intent(in) :: status(:)
        type(hybrid_hw_bump_estimate) :: greek
        real(dp) :: m(3),m2(3),x(3),d(3),se(3)
        integer :: i,n
        greek=empty_bump()
        if (width<=0) return
        greek%half_bump=width/2
        do i=1,4
            if (status(i)==qf_ok) cycle
            greek%status=status(i)
            return
        end do
        n=size(samples,1)
        m=0
        m2=0
        do i=1,n
            x(1)=(samples(i,2)-samples(i,1))/(2*width)
            x(2)=(samples(i,4)-samples(i,3))/width
            x(3)=x(2)-x(1)
            d=x-m
            m=m+d/i
            m2=m2+d*(x-m)
        end do
        se=sqrt(max(0._dp,m2)/(real(n,dp)*(n-1)))
        greek=hybrid_hw_bump_estimate(m(2),se(2),width/2,m(1),se(1),m(3),se(3),qf_ok)
    end function summarize_greek

    pure function empty_bump() result(out)
        type(hybrid_hw_bump_estimate) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=hybrid_hw_bump_estimate(nan,nan,nan,nan,nan,nan,nan,qf_invalid)
    end function empty_bump

    pure function empty_greeks() result(out)
        type(hybrid_hw_portfolio_greeks) :: out
        out=hybrid_hw_portfolio_greeks(empty_bump(),empty_bump())
    end function empty_greeks

    pure elemental subroutine apply_equity_shock(spot,model,bump,new_spot,market,ok)
        real(dp), intent(in) :: spot
        type(hybrid_hw_model), intent(in) :: model
        type(hybrid_hw_market_shock), intent(in) :: bump
        real(dp), intent(out) :: new_spot
        type(hybrid_hw_model), intent(out) :: market
        logical, intent(out) :: ok
        real(dp) :: vol,multiplier

        ok=.false.
        new_spot=spot
        market=model
        if (.not. all(ieee_is_finite([spot,model%equity%v0,bump%spot_pct,bump%initial_vol_points]))) return
        if (spot<1.e-12_dp .or. spot>1.e12_dp .or. model%equity%v0<0 .or. model%equity%v0>100) return
        if (abs(bump%spot_pct)>1.e26_dp .or. abs(bump%initial_vol_points)>1000) return
        if (bump%spot_pct/=0) then
            multiplier=1+bump%spot_pct/100
            new_spot=spot*multiplier
            if (new_spot<1.e-12_dp .or. new_spot>1.e12_dp) return
        end if
        if (bump%initial_vol_points/=0) then
            vol=sqrt(model%equity%v0)+bump%initial_vol_points/100
            if (vol<0 .or. vol>10) return
            market%equity%v0=vol*vol
        end if
        ok=.true.
    end subroutine apply_equity_shock

    pure subroutine init_scenarios(out,nan)
        type(hybrid_hw_scenario_result), intent(out) :: out(:)
        real(dp), intent(in) :: nan
        out%price=nan
        out%standard_error=nan
        out%pnl=nan
        out%paired_error=nan
        out%simulation_steps=0
        out%status=qf_invalid
    end subroutine init_scenarios

    pure subroutine sample_summary(values,mean,se)
        real(dp), intent(in) :: values(:)
        real(dp), intent(out) :: mean,se
        real(dp) :: d,m2
        integer :: i,n
        n=size(values)
        mean=0
        m2=0
        do i=1,n
            d=values(i)-mean
            mean=mean+d/i
            m2=m2+d*(values(i)-mean)
        end do
        se=sqrt(max(0._dp,m2)/(real(n,dp)*(n-1)))
    end subroutine sample_summary

    pure function hybrid_hw_bermudan_dated_strip(side,spot,strike,model,expiry,rate_curve,yield_curve, &
        exercise_days,training,pricing,steps,seed,cash_days,cash_amounts,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:),expiry,exercise_days(:),training,pricing,steps,seed
        real(dp), intent(in) :: spot,strike(:)
        type(hybrid_hw_model), intent(in) :: model
        type(discount_curve), intent(in) :: rate_curve,yield_curve
        integer, intent(in), optional :: cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:)
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(hybrid_hw_bermudan_result) :: out(size(strike))
        type(hybrid_hw_model) :: market
        type(forward_path) :: rate_path,yield_path
        type(exercise_schedule) :: schedule
        type(cash_dividends), allocatable :: dividends
        integer :: asof,status
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=hybrid_hw_bermudan_result(nan,nan,nan,nan,nan,nan,qf_invalid,0)
        asof=curve_valuation_day(rate_curve)
        if (asof/=curve_valuation_day(yield_curve)) then
            out%status=curve_valuation_mismatch
            return
        end if
        if (.not. valid_day(asof) .or. .not. valid_day(expiry) .or. expiry<=asof) return
        if (.not. all(valid_day(exercise_days))) return
        if (any(exercise_days<asof) .or. any(exercise_days>=expiry)) return
        call discount_forward_path(rate_curve,expiry,rate_path,status)
        if (status==qf_ok) call discount_forward_path(yield_curve,expiry,yield_path,status)
        if (status/=qf_ok) then
            out%status=status
            return
        end if
        call make_exercise_schedule(actual_365_fixed(asof,exercise_days),schedule,status)
        if (status/=qf_ok) return
        if (present(cash_days) .neqv. present(cash_amounts)) return
        if (present(cash_days)) then
            if (.not. all(valid_day(cash_days))) return
            if (any(cash_days<=asof) .or. any(cash_days>expiry)) return
            allocate(dividends)
            call make_cash_dividends(actual_365_fixed(asof,cash_days),cash_amounts,dividends,status)
            if (status/=qf_ok) return
        end if
        market=model
        market%forward_time=actual_365_fixed(asof,expiry)
        market%risk_free=rate_path%rates(1)
        market%dividend_yield=yield_path%rates(1)
        out=hybrid_hw_bermudan_strip(side,spot,strike,market,schedule,training,pricing,steps,seed, &
            dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path)
    end function

    pure elemental function discounted_payoff(x,exercise_spot,side,k) result(v)
        type(hybrid_hw_state), intent(in) :: x
        integer, intent(in) :: side
        real(dp), intent(in) :: k,exercise_spot
        real(dp) :: v
        v=x%inverse_numeraire*max(0._dp,side*(exercise_spot-k))
    end function

    pure elemental function should_exercise(x,exercise_spot,side,k,dq,df,past_last_cash,p,slope,constant) result(take)
        type(hybrid_hw_state), intent(in) :: x
        integer, intent(in) :: side
        real(dp), intent(in) :: k,dq,df,exercise_spot,slope,constant
        logical, intent(in) :: past_last_cash
        type(continuation_policy), intent(in) :: p
        logical :: take
        real(dp) :: immediate,lower,estimate,z(3),weighted_bond
        take=.false.
        if (p%rank==0) return
        immediate=discounted_payoff(x,exercise_spot,side,k)
        if (immediate<=0) return
        ! The European intrinsic bound in numeraire units is also a lower
        ! bound for continuing a Bermudan. The strike uses W(t)*P(t,T_leg).
        lower=0
        if (past_last_cash .or. side==qf_put) then
            weighted_bond=df
            if (slope/=0 .or. constant/=0) weighted_bond=df*exp(constant+slope*x%short_rate)
            lower=max(0._dp,side*(x%inverse_numeraire*x%spot*dq-k*weighted_bond))
        end if
        z=[x%spot,x%variance,x%short_rate]/p%scale-p%center
        estimate=dot_product(p%coef,basis(z(1),z(2),z(3)))
        take=immediate>max(lower,estimate)
    end function

    pure function fit_policy(states,y) result(p)
        type(hybrid_hw_state), intent(in) :: states(:)
        real(dp), intent(in) :: y(:)
        type(continuation_policy) :: p
        real(dp), allocatable :: a(:,:)
        real(dp) :: r(terms,terms),b(terms),z(3),norm,x,tol,average
        integer :: kept(terms),cols,n,i,j,k,pass,stat
        n=size(y)
        allocate(a(n,terms),stat=stat)
        if (stat/=0) return
        p%scale=max([1.e-12_dp,1.e-6_dp,1.e-6_dp], &
            [maxval(states%spot),maxval(abs(states%variance)),maxval(abs(states%short_rate))])
        p%center=([sum(states%spot),sum(states%variance),sum(states%short_rate)]/n)/p%scale
        do i=1,n
            z=[states(i)%spot,states(i)%variance,states(i)%short_rate]/p%scale-p%center
            a(i,:)=basis(z(1),z(2),z(3))
        end do
        average=sum(y)/n
        cols=0
        r=0
        b=0
        tol=1.e-10_dp*sqrt(real(n,dp))
        do j=1,terms
            do pass=1,2
                do k=1,cols
                    x=dot_product(a(:,kept(k)),a(:,j))
                    r(k,j)=r(k,j)+x
                    a(:,j)=a(:,j)-x*a(:,kept(k))
                end do
            end do
            norm=sqrt(dot_product(a(:,j),a(:,j)))
            if (norm<=tol) cycle
            cols=cols+1
            kept(cols)=j
            r(cols,j)=norm
            a(:,j)=a(:,j)/norm
            b(cols)=dot_product(a(:,j),y-average)
        end do
        do k=cols,1,-1
            j=kept(k)
            p%coef(j)=(b(k)-dot_product(r(k,j+1:),p%coef(j+1:)))/r(k,j)
        end do
        p%coef(1)=p%coef(1)+average
        p%rank=cols
    end function

    pure function basis(x,v,r) result(b)
        real(dp), intent(in) :: x,v,r
        real(dp) :: b(terms)
        b=[1._dp,x,v,r,x*x,x*v,x*r,v*v,v*r,r*r]
    end function
end module qf_hybrid_hw_bermudan
