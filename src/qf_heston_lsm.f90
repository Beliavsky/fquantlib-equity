! Native qf-equity extension: apply a two-state policy to QE-M Heston or Bates paths.
module qf_heston_lsm
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put
    use qf_heston, only: heston_parameters,bates_jumps
    use qf_heston_mc, only: step_parameters,setup,evolve,valid_model,heston_european_mc,bates_european_mc,heston_mc_result
    use qf_bates_mc_jumps, only: jump_law,prepare_jumps,prepare_jump_mass,draw_log_jump
    use qf_bates_det_jump, only: bates_jump_intensity,bates_mean_intensity,bates_interval_intensity
    use qf_exercise, only: exercise_schedule,exercise_event_grid
    use qf_mc_random, only: counter_pair,mc_seed_limit
    use qf_longstaff_schwartz, only: lsm_result,lsm_bermudan_price
    use qf_cash, only: cash_dividends,cash_event_grid,merge_cash_decisions,cash_decision_spots
    use qf_discount, only: forward_path
    use qf_mc_curves, only: prepare_mc_curve,integrate_mc_curve
    use qf_payoff, only: payoff_at
    implicit none
    private
    integer, parameter :: terms=6
    integer(int64), parameter :: panel_budget=8000000_int64,event_budget=80000000_int64
    ! Domain pairs 7:8 and 9:10 are reserved for fit and held-out Bates jumps.
    integer(int64), parameter :: training_jumps=7_int64,pricing_jumps=9_int64
    real(dp), parameter :: bates_log_spot_limit=log(1.e60_dp)
    type, public :: heston_continuation_fit
        private
        real(dp) :: scale_s=1,scale_v=1,center_s=0,center_v=0,coefficient(terms)=0
        integer :: rank=0
    end type heston_continuation_fit
    type, public :: heston_lsm_result
        type(lsm_result) :: estimate
        integer :: simulation_steps
        real(dp) :: raw_price=0,raw_standard_error=0,stock_beta=0
        logical :: stock_control_used=.false.
    end type heston_lsm_result
    type, public :: sv_mc_position
        real(dp) :: price=0,standard_error=0,ci_lower=0,ci_upper=0
        real(dp) :: raw_price=0,raw_standard_error=0,stock_beta=0
        integer :: pricing_paths=0,status=qf_invalid
    end type sv_mc_position
    public :: heston_bermudan_mc_position,bates_bermudan_mc_position
    type :: strip_state
        real(dp) :: mean=0,m2=0,beta=0,projected_mean=0,projected_m2=0
        integer :: early=0,positive=0,sparse=0,reduced=0
    end type strip_state
    public :: heston_bermudan_mc_strip,bates_bermudan_mc_strip
    public :: heston_bermudan_mc,bates_bermudan_mc,fit_heston_continuation,heston_continuation,exercise_heston
    public :: heston_fit_rank
contains
    pure elemental function heston_fit_rank(fit) result(rank)
        type(heston_continuation_fit), intent(in) :: fit
        integer :: rank
        rank=fit%rank
    end function heston_fit_rank

    pure function fit_heston_continuation(spot,variance,y) result(fit)
        real(dp), intent(in) :: spot(:),variance(:),y(:)
        type(heston_continuation_fit) :: fit
        real(dp), allocatable :: a(:,:),x(:),v(:)
        real(dp) :: r(terms,terms),b(terms),z,norm,tol,avg
        integer :: j,k,pass,n,m,keep(terms),istat
        n=size(spot)
        if (n<terms .or. n/=size(variance) .or. n/=size(y)) return
        if (.not. all(ieee_is_finite(spot)) .or. .not. all(ieee_is_finite(variance)) .or. &
            .not. all(ieee_is_finite(y))) return
        if (minval(spot)<=0 .or. minval(variance)<0 .or. maxval(spot)>1.e60_dp .or. &
            maxval(variance)>1.e6_dp .or. maxval(abs(y))>1.e60_dp) return
        allocate(a(n,terms),x(n),v(n),stat=istat)
        if (istat/=0) return
        fit%scale_s=max(1.e-12_dp,maxval(spot))
        fit%scale_v=max(1.e-6_dp,maxval(variance))
        x=spot/fit%scale_s
        v=variance/fit%scale_v
        fit%center_s=sum(x)/n
        fit%center_v=sum(v)/n
        x=x-fit%center_s
        v=v-fit%center_v
        a(:,1)=1
        a(:,2)=x
        a(:,3)=v
        a(:,4)=x*x
        a(:,5)=x*v
        a(:,6)=v*v
        ! Twice-reorthogonalized modified Gram-Schmidt. Drop unresolved
        ! columns without dropping subsequent independent terms.
        r=0
        b=0
        avg=sum(y)/n
        m=0
        tol=1.e-10_dp*sqrt(real(n,dp))
        do j=1,terms
            do pass=1,2
                do k=1,m
                    z=dot_product(a(:,keep(k)),a(:,j))
                    r(k,j)=r(k,j)+z
                    a(:,j)=a(:,j)-z*a(:,keep(k))
                end do
            end do
            norm=sqrt(dot_product(a(:,j),a(:,j)))
            if (norm<=tol) cycle
            m=m+1
            keep(m)=j
            r(m,j)=norm
            a(:,j)=a(:,j)/norm
            b(m)=dot_product(a(:,j),y-avg)
        end do
        do k=m,1,-1
            j=keep(k)
            fit%coefficient(j)=(b(k)-dot_product(r(k,j+1:),fit%coefficient(j+1:)))/r(k,j)
        end do
        fit%coefficient(1)=fit%coefficient(1)+avg
        fit%rank=m
    end function fit_heston_continuation

    pure elemental function heston_continuation(spot,variance,fit) result(val)
        real(dp), intent(in) :: spot,variance
        type(heston_continuation_fit), intent(in) :: fit
        real(dp) :: val,x,v
        val=huge(1._dp)
        if (fit%rank==0) return
        if (.not. all(ieee_is_finite([spot,variance]))) return
        if (spot<=0 .or. spot>1.e60_dp .or. variance<0 .or. variance>1.e6_dp) return
        x=spot/fit%scale_s-fit%center_s
        v=variance/fit%scale_v-fit%center_v
        val=dot_product(fit%coefficient,[1._dp,x,v,x*x,x*v,v*v])
    end function heston_continuation

    pure elemental logical function exercise_heston(spot,variance,intrinsic,fit) result(take)
        real(dp), intent(in) :: spot,variance,intrinsic
        type(heston_continuation_fit), intent(in) :: fit
        take=.false.
        if (fit%rank==0) return
        if (intrinsic>0) take=heston_continuation(spot,variance,fit)<intrinsic
    end function exercise_heston

    pure elemental logical function stop_at(side,k,exercise_spot,spot,variance,zero_put,fit) result(take)
        integer, intent(in) :: side
        real(dp), intent(in) :: k,exercise_spot,spot,variance,zero_put
        type(heston_continuation_fit), intent(in) :: fit
        real(dp) :: intrinsic
        intrinsic=payoff_at(side,exercise_spot,k)
        if (spot==0) then
            ! Exact continuation if the cash event absorbed the stock.
            take=intrinsic>merge(zero_put,0._dp,side==qf_put)
        else
            take=exercise_heston(spot,variance,intrinsic,fit)
        end if
    end function stop_at

    pure subroutine simulate(log_s,v0,carry,dt,nstep,params,jumps,decisions,before,key,domain,index, &
        spot,exercise_spot,variance,ok,has_jumps,laws,jump_start,jump_domain,curve_carry)
        real(dp), intent(in) :: log_s,v0,carry,dt(:),jumps(:)
        integer, intent(in) :: nstep(:),decisions(:)
        logical, intent(in) :: before
        type(step_parameters), intent(in) :: params(:)
        integer(int64), intent(in) :: key,domain
        integer(int64), intent(inout) :: index
        real(dp), intent(out) :: spot(:),exercise_spot(:),variance(:)
        logical, intent(out) :: ok
        logical, intent(in) :: has_jumps
        type(jump_law), intent(in), allocatable :: laws(:)
        integer(int64), intent(in) :: jump_start,jump_domain
        real(dp), allocatable, intent(in) :: curve_carry(:)
        real(dp) :: x,v,vn,dx,zs,zv,exercise_at,post
        integer :: i,j,branch,h
        logical :: absorbed,after_cash
        x=log_s
        v=v0
        absorbed=.false.
        after_cash=.false.
        do i=1,size(dt)
            if (absorbed) then
                ! Preserve counters across paths. Variance is irrelevant to
                ! all future payoffs on an absorbed path.
                index=index+nstep(i)
                exercise_at=0
                post=0
            else
                do j=1,nstep(i)
                    call counter_pair(index,domain,key,zs,zv)
                    index=index+1
                    call evolve(v,zs,zv,params(i),vn,dx,branch,ok)
                    if (.not. ok) return
                    if (allocated(curve_carry)) then
                        ! Put the exact integrated carry on the last substep:
                        ! there is no payoff or cash observation within this interval.
                        if (j==nstep(i)) x=x+curve_carry(i)
                        x=x+dx
                    else
                        x=x+carry*dt(i)+dx
                    end if
                    if (has_jumps) then
                        if (abs(x)>bates_log_spot_limit .or. vn>1.e6_dp) then
                            ok=.false.
                            return
                        end if
                    else if (x>100 .or. (x< -100 .and. .not. after_cash) .or. vn>1.e6_dp) then
                        ok=.false.
                        return
                    end if
                    v=vn
                end do
                if (has_jumps) then
                    ! Apply the elapsed interval's compensated jump before
                    ! subtracting any cash. A cash-only date is also a node.
                    call draw_log_jump(laws(i),jump_start+i-1,jump_domain,key,dx,ok)
                    if (.not. ok) return
                    x=x+dx
                    if (abs(x)>bates_log_spot_limit) then
                        ok=.false.
                        return
                    end if
                end if
                post=exp(x)
                if (jumps(i)>0) then
                    call cash_decision_spots(exp(x),jumps(i),before,exercise_at,post)
                    absorbed=post==0
                    after_cash=.true.
                    if (.not. absorbed) x=log(post)
                else
                    exercise_at=post
                end if
            end if
            h=decisions(i)
            if (h==0) cycle
            spot(h)=post
            exercise_spot(h)=exercise_at
            variance(h)=v
        end do
        ok=.true.
    end subroutine simulate

    pure elemental function invalid(status) result(out)
        integer, intent(in) :: status
        type(heston_lsm_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_lsm_result(lsm_result(nan,nan,nan,nan,nan,0,0,0,0,0,status),0)
    end function invalid

    pure elemental function heston_bermudan_mc(side,s,k,t,r,q,model,exercise,training_paths,pricing_paths,steps,seed, &
        dividends,exercise_before_cash,rate_path,yield_path,stock_control) &
        result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(heston_parameters), intent(in) :: model
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,steps,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        logical, intent(in), optional :: stock_control
        type(heston_lsm_result) :: out
        type(heston_lsm_result) :: one(1)
        one=heston_bermudan_mc_strip([side],s,[k],t,r,q,model,exercise,training_paths,pricing_paths,steps,seed, &
            dividends,exercise_before_cash,rate_path=rate_path,yield_path=yield_path,stock_control=stock_control)
        out=one(1)
    end function heston_bermudan_mc

    pure elemental function bates_bermudan_mc(side,s,k,t,r,q,model,jumps,exercise,training_paths,pricing_paths,steps,seed, &
        dividends,exercise_before_cash,rate_path,yield_path,stock_control,jump_intensity) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        type(bates_jump_intensity), intent(in), optional :: jump_intensity
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,steps,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        logical, intent(in), optional :: stock_control
        type(heston_lsm_result) :: out
        type(heston_lsm_result) :: one(1)
        one=bates_bermudan_mc_strip([side],s,[k],t,r,q,model,jumps,exercise,training_paths,pricing_paths,steps,seed, &
            dividends,exercise_before_cash,rate_path,yield_path,stock_control,jump_intensity)
        out=one(1)
    end function bates_bermudan_mc

    pure function heston_bermudan_mc_strip(side,s,k,t,r,q,model,exercise,training_paths,pricing_paths,steps,seed, &
        dividends,exercise_before_cash,rate_path,yield_path,stock_control) &
        result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(heston_parameters), intent(in) :: model
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,steps,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        logical, intent(in), optional :: stock_control
        type(heston_lsm_result) :: out(size(k))
        call scheduled_mc(side,s,k,t,r,q,model,out,exercise,training_paths,pricing_paths,steps,seed, &
            dividends,exercise_before_cash,rate_path=rate_path,yield_path=yield_path,stock_control=stock_control)
    end function heston_bermudan_mc_strip

    pure function bates_bermudan_mc_strip(side,s,k,t,r,q,model,jumps,exercise,training_paths,pricing_paths,steps,seed, &
        dividends,exercise_before_cash,rate_path,yield_path,stock_control,jump_intensity) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        type(bates_jump_intensity), intent(in), optional :: jump_intensity
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,steps,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        logical, intent(in), optional :: stock_control
        type(heston_lsm_result) :: out(size(k))
        call scheduled_mc(side,s,k,t,r,q,model,out,exercise,training_paths,pricing_paths,steps,seed, &
            dividends,exercise_before_cash,stochastic_jumps=jumps,rate_path=rate_path,yield_path=yield_path, &
            stock_control=stock_control,jump_intensity=jump_intensity)
    end function bates_bermudan_mc_strip

    pure subroutine heston_bermudan_mc_position(side,s,k,t,r,q,model,quantity,out,position, &
        exercise,training_paths,pricing_paths,steps,seed, &
        dividends,exercise_before_cash,rate_path,yield_path,stock_control)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(heston_parameters), intent(in) :: model
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,steps,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        logical, intent(in), optional :: stock_control
        real(dp), intent(in) :: quantity(:)
        type(heston_lsm_result), intent(out) :: out(size(k))
        type(sv_mc_position), intent(out) :: position
        call scheduled_mc(side,s,k,t,r,q,model,out,exercise,training_paths,pricing_paths,steps,seed, &
            dividends,exercise_before_cash,rate_path=rate_path,yield_path=yield_path,stock_control=stock_control, &
            quantity=quantity,position=position)
    end subroutine heston_bermudan_mc_position

    pure subroutine bates_bermudan_mc_position(side,s,k,t,r,q,model,jumps,quantity,out,position, &
        exercise,training_paths,pricing_paths,steps,seed, &
        dividends,exercise_before_cash,rate_path,yield_path,stock_control,jump_intensity)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        type(bates_jump_intensity), intent(in), optional :: jump_intensity
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,steps,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        logical, intent(in), optional :: stock_control
        real(dp), intent(in) :: quantity(:)
        type(heston_lsm_result), intent(out) :: out(size(k))
        type(sv_mc_position), intent(out) :: position
        call scheduled_mc(side,s,k,t,r,q,model,out,exercise,training_paths,pricing_paths,steps,seed, &
            dividends,exercise_before_cash,stochastic_jumps=jumps,rate_path=rate_path,yield_path=yield_path, &
            stock_control=stock_control,jump_intensity=jump_intensity, &
            quantity=quantity,position=position)
    end subroutine bates_bermudan_mc_position

    pure subroutine scheduled_mc(side,s,k,t,r,q,model,out,exercise,training_paths,pricing_paths,steps,seed, &
        dividends,exercise_before_cash,stochastic_jumps,rate_path,yield_path,stock_control,quantity,position,jump_intensity)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(heston_parameters), intent(in) :: model
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,steps,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(forward_path), intent(in), optional :: rate_path,yield_path
        logical, intent(in), optional :: stock_control
        type(heston_lsm_result), intent(out) :: out(size(k))
        real(dp), intent(in), optional :: quantity(:)
        type(sv_mc_position), intent(out), optional :: position
        type(bates_jumps), intent(in), optional :: stochastic_jumps
        type(bates_jump_intensity), intent(in), optional :: jump_intensity
        type(bates_jumps) :: effective_jumps
        real(dp) :: interval_start
        logical :: varying_jumps
        type(forward_path), allocatable :: active_rate,active_yield
        type(jump_law) :: horizon
        type(jump_law), allocatable :: laws(:)
        type(heston_mc_result) :: european
        type(step_parameters), allocatable :: params(:)
        type(heston_continuation_fit), allocatable :: policy(:,:)
        type(strip_state), allocatable :: stat(:)
        integer, allocatable :: active(:)
        logical, allocatable :: valid(:)
        real(dp), allocatable :: control_sample(:)
        real(dp), allocatable :: tau(:),events(:),times(:),dt(:),discount(:),step_discount(:)
        real(dp), allocatable :: cash_tau(:),cash_times(:),amounts(:),nodes(:),jumps(:),zero_put(:)
        real(dp), allocatable :: spot(:),exercise_spot(:),variance(:),sp(:,:),esp(:,:),va(:,:),value(:),x(:),v(:),y(:)
        integer, allocatable :: nstep(:),decisions(:)
        real(dp), allocatable :: curve_carry(:),integral_r(:),integral_q(:),decision_r(:)
        real(dp) :: rate,yield,best_future
        real(dp) :: fixed_pay,portfolio_raw,portfolio_adjusted,beta_total,raw_mean,raw_m2,adjusted_mean,adjusted_m2
        logical :: weighted,position_valid,fit_needed
        real(dp) :: qi(1),expected_stock,projected,projected_se,energy,tol
        real(dp) :: carry,log_s,now_value,sample,delta,se,multiple,control_delta
        integer :: n,m,nn,nt,np,ns,sd,status,i,j,h,c,l,nc,na,count_itm,total
        integer(int64) :: key,index
        logical :: today,ok,before,store_pre,has_jumps,curved,use_control
        out=invalid(qf_invalid)
        weighted=present(position) .and. present(quantity)
        position_valid=weighted
        nc=size(k)
        if (size(side)/=nc .or. nc==0) return
        if (.not. valid_model(model) .or. .not. all(ieee_is_finite([s,t,r,q]))) return
        if (s<1.e-12_dp .or. s>1.e12_dp .or. t<0 .or. t>100) return
        allocate(valid(nc),stat=status)
        if (status/=0) then
            out=invalid(qf_no_convergence)
            return
        end if
        valid=.false.
        do c=1,nc
            if (side(c)/=qf_call .and. side(c)/=qf_put) cycle
            if (.not. ieee_is_finite(k(c))) cycle
            valid(c)=k(c)>=1.e-12_dp .and. k(c)<=1.e12_dp
        end do
        if (weighted) then
            if (size(quantity)/=nc) return
            if (.not. all(ieee_is_finite(quantity))) return
            if (maxval(abs(quantity))>1.e12_dp) return
            position_valid=.not. any((.not. valid) .and. quantity/=0)
        end if
        if (.not. any(valid)) return
        call prepare_mc_curve(rate_path,t,r,active_rate,rate,ok)
        if (.not. ok) return
        call prepare_mc_curve(yield_path,t,q,active_yield,yield,ok)
        if (.not. ok) return
        curved=allocated(active_rate) .or. allocated(active_yield)
        nt=32768
        np=65536
        ns=64
        sd=42
        if (present(training_paths)) nt=training_paths
        if (present(pricing_paths)) np=pricing_paths
        if (present(steps)) ns=steps
        if (present(seed)) sd=seed
        key=int(sd,int64)
        if (min(nt,np)<2 .or. max(nt,np)>2000000 .or. ns<1 .or. ns>16384 .or. key<0 .or. key>=mc_seed_limit) return
        has_jumps=.false.
        varying_jumps=.false.
        if (present(stochastic_jumps)) then
            effective_jumps=stochastic_jumps
            if (present(jump_intensity)) then
                effective_jumps%intensity=bates_mean_intensity(t,jump_intensity)
                if (.not.ieee_is_finite(effective_jumps%intensity)) return
                varying_jumps=jump_intensity%mean_reversion>0 .and. jump_intensity%initial/=jump_intensity%long_run
            end if
            call prepare_jumps(t,effective_jumps,horizon,ok)
            if (.not. ok) return
            has_jumps=horizon%active
        end if
        today=.false.
        m=0
        if (present(exercise)) then
            call exercise_event_grid(exercise,t,tau,status,events)
            if (status/=qf_ok) return
            m=size(events)
            if (m>0) today=events(1)==0
        end if
        before=.false.
        if (present(exercise_before_cash)) before=exercise_before_cash
        call cash_event_grid(dividends,t,1._dp,cash_tau,amounts,status,cash_times)
        if (status/=qf_ok) return
        use_control=.false.
        if (present(stock_control)) use_control=stock_control
        if (use_control .and. size(amounts)>0) return
        if (.not. weighted .and. m==0 .and. size(amounts)==0) then
            do c=1,nc
                if (.not. valid(c)) cycle
                if (has_jumps) then
                    european=bates_european_mc(side(c),s,k(c),t,r,q,model,effective_jumps,np,ns,sd,rate_path,yield_path)
                else
                    european=heston_european_mc(side(c),s,k(c),t,r,q,model,np,ns,sd,rate_path,yield_path)
                end if
                if (european%status/=qf_ok) then
                    out(c)=invalid(european%status)
                    cycle
                end if
                out(c)=heston_lsm_result(lsm_result(european%price,european%standard_error,european%ci_lower, &
                    european%ci_upper,0._dp,0,european%paths,european%positive_payoffs,0,0,qf_ok),european%steps)
            end do
            return
        end if
        ! Identical constant-variance special case and seed: reuse existing LSM.
        if (t==0) then
            fixed_pay=0
            do c=1,nc
                if (.not. valid(c)) cycle
                sample=payoff_at(side(c),s,k(c))
                out(c)=heston_lsm_result(lsm_result(sample,0._dp,sample,sample,0._dp,0,0,0,0,0,qf_ok),0)
                if (weighted) fixed_pay=fixed_pay+quantity(c)*sample
            end do
            if (position_valid) call finalize_position(position,fixed_pay,0._dp,fixed_pay,0._dp,0._dp,0)
            return
        end if
        if (.not. weighted .and. .not. curved .and. .not. has_jumps .and. &
            ((model%sigma==0 .and. (model%kappa==0 .or. model%theta==model%v0)) .or. &
            (model%v0==0 .and. (model%theta==0 .or. model%kappa==0)))) then
            do c=1,nc
                if (.not. valid(c)) cycle
                out(c)=heston_lsm_result(lsm_bermudan_price(side(c),s,k(c),t,rate,yield,sqrt(model%v0),exercise,nt,np,sd, &
                    dividends,exercise_before_cash),0)
            end do
            return
        end if
        fit_needed=m>0 .or. (weighted .and. use_control)
        n=m+1
        if (today) n=n-1
        if (int(nc,int64)*max(1,n-1)>panel_budget) return
        allocate(times(n),discount(n),step_discount(n),spot(n),exercise_spot(n),variance(n),zero_put(n-1), &
            policy(n-1,nc),stat(nc),active(nc),stat=status)
        if (status/=0) then
            out=invalid(qf_no_convergence)
            return
        end if
        if (n>1) times(:n-1)=events(m-n+2:m)
        times(n)=t
        call merge_cash_decisions(times,cash_times,amounts,nodes,jumps,decisions)
        nn=size(nodes)
        store_pre=before .and. any(jumps>0 .and. decisions>0)
        if (fit_needed) then
            if (int(nt,int64)*n>panel_budget) return
            if (store_pre .and. 3_int64*nt*n>2*panel_budget) return
        end if
        allocate(dt(nn),nstep(nn),params(nn),stat=status)
        if (status/=0) then
            out=invalid(qf_no_convergence)
            return
        end if
        if (has_jumps) then
            allocate(laws(nn),stat=status)
            if (status/=0) then
                out=invalid(qf_no_convergence)
                return
            end if
        end if
        if (curved) then
            allocate(integral_r(nn),integral_q(nn),decision_r(n),curve_carry(nn),stat=status)
            if (status/=0) then
                out=invalid(qf_no_convergence)
                return
            end if
            call integrate_mc_curve(nodes,rate,active_rate,integral_r)
            call integrate_mc_curve(nodes,yield,active_yield,integral_q)
            do i=1,nn
                if (decisions(i)>0) decision_r(decisions(i))=integral_r(i)
            end do
            curve_carry=integral_r-integral_q
            curve_carry(2:)=curve_carry(2:)-curve_carry(:nn-1)
            discount=exp(-decision_r)
            step_discount(1)=discount(1)
            step_discount(2:)=exp(-(decision_r(2:)-decision_r(:n-1)))
            ! At the absorbing zero boundary the best remaining put payoff
            ! is at the future decision with the largest discount factor.
            best_future=decision_r(n)
            do i=n-1,1,-1
                zero_put(i)=exp(decision_r(i)-best_future)
                best_future=min(best_future,decision_r(i))
            end do
        else
            discount=exp(-rate*times)
            step_discount(1)=exp(-rate*times(1))
            step_discount(2:)=exp(-rate*(times(2:)-times(:n-1)))
            do i=1,n-1
                zero_put(i)=exp(-rate*(merge(times(i+1),t,rate>0)-times(i)))
            end do
        end if
        dt(1)=nodes(1)
        dt(2:)=nodes(2:)-nodes(:nn-1)
        interval_start=0
        do i=1,nn
            if (has_jumps) then
                if (varying_jumps) then
                    call prepare_jump_mass(bates_interval_intensity(interval_start,nodes(i),jump_intensity), &
                                           effective_jumps,laws(i),ok)
                else
                    call prepare_jumps(dt(i),effective_jumps,laws(i),ok)
                end if
                if (.not. ok) return
            end if
            interval_start=nodes(i)
            multiple=(dt(i)/t)*ns
            nstep(i)=max(1,ceiling(multiple-16*epsilon(1._dp)*multiple))
            if ((has_jumps .or. curved .or. weighted) .and. (model%sigma==0 .or. &
                (model%v0==0 .and. (model%theta==0 .or. model%kappa==0)))) nstep(i)=1
            dt(i)=dt(i)/nstep(i)
            params(i)=setup(dt(i),model)
        end do
        total=sum(nstep)
        if (.not. fit_needed) nt=0
        if (int(max(nt,np),int64)*total>event_budget) return
        where(valid) out=invalid(qf_no_convergence)
        if (position_valid) position%status=qf_no_convergence
        log_s=log(s)
        carry=rate-yield
        energy=0
        expected_stock=0
        if (use_control) then
            call integrate_mc_curve([t],yield,active_yield,qi)
            expected_stock=s*exp(-qi(1))
        end if
        if (fit_needed) then
            allocate(sp(nt,n),va(nt,n),value(nt),x(nt),v(nt),y(nt),stat=status)
            if (status/=0) return
            if (store_pre) then
                allocate(esp(nt,n),stat=status)
                if (status/=0) return
            end if
            index=0
            do h=1,nt
                call simulate(log_s,model%v0,carry,dt,nstep,params,jumps,decisions,before,key,3_int64,index, &
                    spot,exercise_spot,variance,ok,has_jumps,laws,int(h-1,int64)*nn,training_jumps, &
                    curve_carry)
                if (.not. ok) return
                sp(h,:)=spot
                if (store_pre) esp(h,:)=exercise_spot
                va(h,:)=variance
            end do
            if (use_control) then
                allocate(control_sample(nt),stat=status)
                if (status/=0) return
                control_sample=discount(n)*sp(:,n)
                tol=32*epsilon(1._dp)*max(1._dp,maxval(abs(control_sample)))
                control_sample=control_sample-sum(control_sample)/nt
                energy=dot_product(control_sample,control_sample)
                if (energy<=nt*tol**2) energy=0
            end if
            do c=1,nc
                if (.not. valid(c)) cycle
                value=payoff_at(side(c),sp(:,n),k(c))
                do i=n-1,1,-1
                    value=value*step_discount(i+1)
                    count_itm=0
                    do h=1,nt
                        if (sp(h,i)==0) cycle
                        sample=sp(h,i)
                        if (store_pre) sample=esp(h,i)
                        if (payoff_at(side(c),sample,k(c))<=0) cycle
                        count_itm=count_itm+1
                        x(count_itm)=sp(h,i)
                        v(count_itm)=va(h,i)
                        y(count_itm)=value(h)
                    end do
                    if (count_itm<terms) then
                        stat(c)%sparse=stat(c)%sparse+1
                    else
                        policy(i,c)=fit_heston_continuation(x(:count_itm),v(:count_itm),y(:count_itm))
                        if (policy(i,c)%rank==0) then
                            if (weighted) then
                                if (quantity(c)/=0) then
                                    position_valid=.false.
                                    position%status=qf_no_convergence
                                end if
                            end if
                            valid(c)=.false.
                            exit
                        end if
                        if (policy(i,c)%rank<terms) stat(c)%reduced=stat(c)%reduced+1
                    end if
                    do h=1,nt
                        sample=sp(h,i)
                        if (store_pre) sample=esp(h,i)
                        if (stop_at(side(c),k(c),sample,sp(h,i),va(h,i),k(c)*zero_put(i),policy(i,c))) &
                            value(h)=payoff_at(side(c),sample,k(c))
                    end do
                end do
                if (.not. valid(c)) cycle
                now_value=payoff_at(side(c),s,k(c))
                if (today .and. now_value>step_discount(1)*sum(value)/nt) then
                    out(c)=heston_lsm_result(lsm_result(now_value,0._dp,now_value,now_value,1._dp,nt,0,0, &
                        stat(c)%sparse,stat(c)%reduced,qf_ok),total)
                    valid(c)=.false.
                    cycle
                end if
                if (energy>0) then
                    ! Coefficients from the training panel, never held-out paths.
                    y=step_discount(1)*value
                    y=y-sum(y)/nt
                    stat(c)%beta=dot_product(control_sample,y)/energy
                end if
            end do
            deallocate(sp,va,value,x,v,y)
            if (allocated(esp)) deallocate(esp)
        end if
        fixed_pay=0
        beta_total=0
        if (position_valid) then
            do c=1,nc
                if (quantity(c)==0) cycle
                if (valid(c)) then
                    beta_total=beta_total+quantity(c)*stat(c)%beta
                else if (out(c)%estimate%status==qf_ok) then
                    fixed_pay=fixed_pay+quantity(c)*out(c)%estimate%price
                end if
            end do
        end if
        na=0
        do c=1,nc
            if (.not. valid(c)) cycle
            na=na+1
            active(na)=c
        end do
        if (na==0) then
            if (position_valid) call finalize_position(position,fixed_pay,0._dp,fixed_pay,0._dp,0._dp,0)
            return
        end if
        raw_mean=0
        raw_m2=0
        adjusted_mean=0
        adjusted_m2=0
        index=0
        do h=1,np
            call simulate(log_s,model%v0,carry,dt,nstep,params,jumps,decisions,before,key,4_int64,index, &
                spot,exercise_spot,variance,ok,has_jumps,laws,int(h-1,int64)*nn,pricing_jumps,curve_carry)
            if (.not. ok) return
            control_delta=0
            if (use_control) control_delta=discount(n)*spot(n)-expected_stock
            portfolio_raw=fixed_pay
            do l=1,na
                c=active(l)
                associate(st=>stat(c))
                    j=n
                    do i=1,n-1
                        if (.not. stop_at(side(c),k(c),exercise_spot(i),spot(i),variance(i),k(c)*zero_put(i),policy(i,c))) cycle
                        j=i
                        st%early=st%early+1
                        exit
                    end do
                    sample=discount(j)*payoff_at(side(c),exercise_spot(j),k(c))
                    if (position_valid) portfolio_raw=portfolio_raw+quantity(c)*sample
                    if (sample>0) st%positive=st%positive+1
                    delta=sample-st%mean
                    st%mean=st%mean+delta/h
                    st%m2=st%m2+delta*(sample-st%mean)
                    if (st%beta/=0) then
                        projected=sample-st%beta*control_delta
                        delta=projected-st%projected_mean
                        st%projected_mean=st%projected_mean+delta/h
                        st%projected_m2=st%projected_m2+delta*(projected-st%projected_mean)
                    end if
                end associate
            end do
            if (position_valid) then
                delta=portfolio_raw-raw_mean
                raw_mean=raw_mean+delta/h
                raw_m2=raw_m2+delta*(portfolio_raw-raw_mean)
                if (beta_total/=0) then
                    portfolio_adjusted=portfolio_raw-beta_total*control_delta
                    delta=portfolio_adjusted-adjusted_mean
                    adjusted_mean=adjusted_mean+delta/h
                    adjusted_m2=adjusted_m2+delta*(portfolio_adjusted-adjusted_mean)
                end if
            end if
        end do
        if (position_valid) then
            se=sqrt(max(0._dp,raw_m2)/real(np-1,dp)/np)
            if (beta_total/=0) then
                projected_se=sqrt(max(0._dp,adjusted_m2)/real(np-1,dp)/np)
                call finalize_position(position,raw_mean,se,adjusted_mean,projected_se,beta_total,np)
            else
                call finalize_position(position,raw_mean,se,raw_mean,se,0._dp,np)
            end if
        end if
        do l=1,na
            c=active(l)
            associate(st=>stat(c))
                se=sqrt(max(0._dp,st%m2)/real(np-1,dp)/np)
                out(c)=heston_lsm_result(lsm_result(st%mean,se,max(0._dp,st%mean-1.96_dp*se),st%mean+1.96_dp*se, &
                    real(st%early,dp)/np,nt,np,st%positive,st%sparse,st%reduced,qf_ok),total)
                out(c)%raw_price=st%mean
                out(c)%raw_standard_error=se
                if (st%beta/=0) then
                    projected_se=sqrt(max(0._dp,st%projected_m2)/real(np-1,dp)/np)
                    out(c)%stock_beta=st%beta
                    out(c)%stock_control_used=.true.
                    out(c)%estimate%price=st%projected_mean
                    out(c)%estimate%standard_error=projected_se
                    out(c)%estimate%ci_lower=st%projected_mean-1.96_dp*projected_se
                    out(c)%estimate%ci_upper=st%projected_mean+1.96_dp*projected_se
                end if
            end associate
        end do
    end subroutine scheduled_mc
    pure elemental subroutine finalize_position(position,raw,se_raw,estimate,se,beta,paths)
        type(sv_mc_position), intent(out) :: position
        real(dp), intent(in) :: raw,se_raw,estimate,se,beta
        integer, intent(in) :: paths
        position=sv_mc_position(estimate,se,estimate-1.96_dp*se,estimate+1.96_dp*se,raw,se_raw,beta,paths,qf_ok)
    end subroutine finalize_position
end module qf_heston_lsm
