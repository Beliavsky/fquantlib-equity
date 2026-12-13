! Shared Heston/Bates paths for European and independently exercisable Bermudan legs.
module qf_sv_mc_calendar
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters,bates_jumps
    use qf_heston_mc, only: step_parameters,setup,evolve,valid_model
    use qf_bates_mc_jumps, only: jump_law,prepare_jumps,draw_log_jump
    use qf_mc_random, only: counter_pair,mc_seed_limit
    use qf_discount, only: forward_path
    use qf_mc_curves, only: prepare_mc_curve,integrate_mc_curve
    use qf_exercise, only: exercise_schedule,exercise_event_grid
    use qf_heston_lsm, only: heston_lsm_result,sv_mc_position,heston_bermudan_mc_position,bates_bermudan_mc_position, &
        heston_continuation_fit,fit_heston_continuation,exercise_heston
    use qf_cash, only: cash_dividends,make_cash_dividends,cash_event_grid,cash_decision_spots
    use qf_payoff, only: payoff_at
    implicit none
    private
    integer, parameter, public :: max_calendar_contracts=4096
    integer(int64), parameter :: diffusion_domain=11_int64,jump_domain=12_int64,event_budget=80000000_int64
    integer(int64), parameter :: training_diffusion=14_int64,training_jumps=15_int64,panel_budget=8000000_int64
    integer, parameter, public :: max_calendar_events=32768
    type :: leg_schedule
        real(dp), allocatable :: times(:)
        integer :: offset=0,count=0
    end type leg_schedule
    type, public :: calendar_mc_value
        real(dp) :: price=0,standard_error=0,ci_lower=0,ci_upper=0
        integer :: status=qf_invalid
        real(dp) :: early_exercise_fraction=0
    end type calendar_mc_value
    type, public :: calendar_mc_result
        type(calendar_mc_value), allocatable :: legs(:)
        type(calendar_mc_value) :: position
        integer :: pricing_paths=0,simulation_steps=0,expiry_count=0,training_paths=0,event_count=0
    end type calendar_mc_result
    public :: cash_dividends,make_cash_dividends
    public :: heston_bermudan_mc_calendar,bates_bermudan_mc_calendar
    public :: heston_european_mc_calendar,bates_european_mc_calendar,heston_parameters,bates_jumps
contains
    pure function heston_european_mc_calendar(side,s,k,t,r,q,model,quantity,paths,steps,seed,rate_path,yield_path) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t(:),r,q,quantity(:)
        type(heston_parameters), intent(in) :: model
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(calendar_mc_result) :: out
        out=price_calendar(side,s,k,t,r,q,model,quantity,paths,steps,seed,rate_path,yield_path)
    end function heston_european_mc_calendar

    pure function bates_european_mc_calendar(side,s,k,t,r,q,model,jumps,quantity,paths,steps,seed, &
        rate_path,yield_path) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t(:),r,q,quantity(:)
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(calendar_mc_result) :: out
        out=price_calendar(side,s,k,t,r,q,model,quantity,paths,steps,seed,rate_path,yield_path,jumps)
    end function bates_european_mc_calendar

    pure function heston_bermudan_mc_calendar(side,s,k,t,r,q,model,quantity,schedules, &
        training_paths,paths,steps,seed,rate_path,yield_path, &
        dividends,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t(:),r,q,quantity(:)
        type(heston_parameters), intent(in) :: model
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in) :: schedules(:)
        integer, intent(in), optional :: training_paths
        type(calendar_mc_result) :: out
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        out=price_calendar(side,s,k,t,r,q,model,quantity,paths,steps,seed,rate_path,yield_path, &
            schedules=schedules,training_paths=training_paths,dividends=dividends, &
            exercise_before_cash=exercise_before_cash,expiry_before_cash=expiry_before_cash)
    end function heston_bermudan_mc_calendar

    pure function bates_bermudan_mc_calendar(side,s,k,t,r,q,model,jumps,quantity, &
        schedules,training_paths,paths,steps,seed,rate_path,yield_path, &
        dividends,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t(:),r,q,quantity(:)
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in) :: schedules(:)
        integer, intent(in), optional :: training_paths
        type(calendar_mc_result) :: out
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        out=price_calendar(side,s,k,t,r,q,model,quantity,paths,steps,seed,rate_path,yield_path,jumps, &
            schedules,training_paths,dividends,exercise_before_cash,expiry_before_cash)
    end function bates_bermudan_mc_calendar

    pure function price_calendar(side,s,k,t,r,q,model,quantity,paths,steps,seed,rate_path,yield_path,jumps, &
        schedules,training_paths,dividends,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t(:),r,q,quantity(:)
        type(heston_parameters), intent(in) :: model
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(bates_jumps), intent(in), optional :: jumps
        type(exercise_schedule), intent(in), optional :: schedules(:)
        integer, intent(in), optional :: training_paths
        type(calendar_mc_result) :: out
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(leg_schedule), allocatable :: schedule(:)
        type(heston_continuation_fit), allocatable :: policy(:)
        type(heston_lsm_result), allocatable :: common_legs(:)
        type(sv_mc_position) :: common_pos
        type(forward_path), allocatable :: rates,yields
        type(step_parameters), allocatable :: p(:)
        type(jump_law), allocatable :: laws(:)
        type(jump_law) :: horizon
        integer :: nc,ne,i,j,c,h,l,which,np,ns,nstep,st,nt,nd,nall,gap,b,e,u,next,count_itm,ncash,i_cash
        integer, allocatable :: order(:),slot(:),substeps(:),mapped(:),early(:)
        integer(int64) :: index,key
        real(dp), allocatable :: nodes(:),rr(:),qq(:),df(:),growth(:),state(:),mean(:),m2(:)
        real(dp), allocatable :: all_nodes(:),tau(:),variance(:),spots(:,:),variances(:,:),y(:),xs(:),vs(:),ys(:)
        real(dp), allocatable :: cash_tau(:),cash_times(:),amounts(:),cash(:),pre(:),pre_spots(:,:),zero_value(:)
        real(dp) :: at_exercise,best_future,tol
        logical :: before,expiry_pre,used_early
        logical, allocatable :: immediate(:),is_expiry(:)
        real(dp) :: tmax,rate,yield,last,cumulative,dt,multiple,logspot,part,total,m,s2,intrinsic
        logical :: ok,active,deterministic,common
        nc=size(k)
        if (nc==0 .or. nc>max_calendar_contracts) return
        allocate(out%legs(nc),stat=st)
        if (st/=0) then
            out%position%status=qf_no_convergence
            return
        end if
        if (size(t)/=nc .or. size(quantity)/=nc .or. size(side)/=nc) return
        if (.not. all(ieee_is_finite([s,r,q])) .or. .not. valid_model(model)) return
        if (.not. all(ieee_is_finite(k)) .or. .not. all(ieee_is_finite(t)) .or. &
            .not. all(ieee_is_finite(quantity))) return
        if (s<1.e-12_dp .or. s>1.e12_dp .or. minval(k)<1.e-12_dp .or. maxval(k)>1.e12_dp) return
        if (minval(t)<0 .or. maxval(t)>100 .or. maxval(abs(quantity))>1.e12_dp) return
        if (any(side/=qf_call .and. side/=qf_put)) return
        tmax=maxval(t)
        call prepare_mc_curve(rate_path,tmax,r,rates,rate,ok)
        if (.not. ok) return
        call prepare_mc_curve(yield_path,tmax,q,yields,yield,ok)
        if (.not. ok) return
        np=65536
        ns=64
        key=42
        if (present(paths)) np=paths
        if (present(steps)) ns=steps
        if (present(seed)) key=int(seed,int64)
        if (np<2 .or. np>2000000 .or. ns<1 .or. ns>16384 .or. key<0 .or. key>=mc_seed_limit) return
        active=.false.
        if (present(jumps)) then
            call prepare_jumps(tmax,jumps,horizon,ok)
            if (.not. ok) return
            active=horizon%active
        end if
        nt=32768
        if (present(training_paths)) nt=training_paths
        if (nt<2 .or. nt>2000000) return
        allocate(schedule(nc),stat=st)
        if (st/=0) then
            out%position%status=qf_no_convergence
            return
        end if
        nd=0
        common=all(t==t(1))
        if (present(schedules)) then
            if (size(schedules)/=nc) return
            do c=1,nc
                call exercise_event_grid(schedules(c),t(c),tau,st,schedule(c)%times)
                if (st/=qf_ok) return
                schedule(c)%count=size(tau)
                schedule(c)%offset=nd
                nd=nd+size(tau)
                if (nc+nd>max_calendar_events) return
                if (common .and. c>1) then
                    if (schedule(c)%count/=schedule(1)%count) then
                        common=.false.
                    else
                        common=all(schedule(c)%times==schedule(1)%times)
                    end if
                end if
            end do
        end if
        call cash_event_grid(dividends,tmax,1._dp,cash_tau,amounts,st,cash_times,allow_at_maturity=.true.)
        if (st/=qf_ok) return
        ncash=size(amounts)
        if (nt>0 .and. nd==0) nt=0
        before=.false.
        expiry_pre=.false.
        if (present(exercise_before_cash)) before=exercise_before_cash
        if (present(expiry_before_cash)) expiry_pre=expiry_before_cash
        if (ncash==0) then
            before=.false.
            expiry_pre=.false.
        else if (cash_times(ncash)==tmax) then
            common=.false.
        end if
        if (nd>0 .and. common) then
            ! Preserve the existing seeded common-strip estimator.
            allocate(common_legs(nc),stat=st)
            if (st/=0) then
                out%position%status=qf_no_convergence
                return
            end if
            if (present(jumps)) then
                call bates_bermudan_mc_position(side,s,k,tmax,r,q,model,jumps,quantity,common_legs,common_pos, &
                    schedules(1),nt,np,ns,int(key),dividends,before,rate_path,yield_path)
            else
                call heston_bermudan_mc_position(side,s,k,tmax,r,q,model,quantity,common_legs,common_pos, &
                    schedules(1),nt,np,ns,int(key),dividends,before,rate_path,yield_path)
            end if
            do c=1,nc
                associate(v=>common_legs(c)%estimate)
                    out%legs(c)=calendar_mc_value(v%price,v%standard_error,v%ci_lower,v%ci_upper,v%status, &
                        v%early_exercise_fraction)
                end associate
            end do
            out%position=calendar_mc_value(common_pos%price,common_pos%standard_error,common_pos%ci_lower, &
                common_pos%ci_upper,common_pos%status)
            out%pricing_paths=common_pos%pricing_paths
            do c=1,nc
                out%training_paths=max(out%training_paths,common_legs(c)%estimate%training_paths)
            end do
            out%simulation_steps=maxval(common_legs%simulation_steps)
            out%expiry_count=1
            out%event_count=schedule(1)%count+1
            do i=1,ncash
                if (any(abs(schedule(1)%times-cash_times(i))<=8*epsilon(tmax)*tmax)) cycle
                out%event_count=out%event_count+1
            end do
            return
        end if
        out%position%status=qf_no_convergence
        out%legs%status=qf_no_convergence
        nall=nc+nd+ncash
        if (nall>max_calendar_events) return
        allocate(order(nall),mapped(nall),slot(nc),nodes(nall),all_nodes(nall),stat=st)
        if (st/=0) return
        all_nodes(:nc)=t
        do c=1,nc
            if (schedule(c)%count==0) cycle
            b=nc+schedule(c)%offset+1
            all_nodes(b:b+schedule(c)%count-1)=schedule(c)%times
        end do
        ! Snap nearly coincident exercise/expiry dates to the actual
        ! cash date, but never move valuation or outside the horizon.
        do i=1,ncash
            all_nodes(nc+nd+i)=cash_times(i)
            do j=1,nc+nd
                tol=8*epsilon(tmax)*all_nodes(j)
                if (abs(all_nodes(j)-cash_times(i))<=tol) all_nodes(j)=cash_times(i)
            end do
        end do
        order=[(i,i=1,nall)]
        gap=nall/2
        do while (gap>0)
            do i=gap+1,nall
                which=order(i)
                j=i-gap
                do while (j>=1)
                    if (all_nodes(order(j))<=all_nodes(which)) exit
                    order(j+gap)=order(j)
                    j=j-gap
                end do
                order(j+gap)=which
            end do
            gap=gap/2
        end do
        ne=1
        nodes(1)=all_nodes(order(1))
        mapped(order(1))=1
        do i=2,nall
            c=order(i)
            if (all_nodes(c)>nodes(ne)) then
                ne=ne+1
                nodes(ne)=all_nodes(c)
            end if
            mapped(c)=ne
        end do
        slot=mapped(:nc)
        allocate(variance(ne),policy(nd),immediate(nc),early(nc),is_expiry(ne),cash(ne),pre(ne),zero_value(nd),stat=st)
        if (st/=0) return
        immediate=.false.
        early=0
        is_expiry=.false.
        cash=0
        do i=1,ncash
            i_cash=mapped(nc+nd+i)
            cash(i_cash)=cash(i_cash)+amounts(i)
        end do
        do c=1,nc
            is_expiry(slot(c))=.true.
        end do
        allocate(rr(ne),qq(ne),df(ne),growth(ne),state(ne),substeps(ne),p(ne),laws(ne),mean(nc),m2(nc),stat=st)
        if (st/=0) return
        call integrate_mc_curve(nodes(:ne),rate,rates,rr)
        call integrate_mc_curve(nodes(:ne),yield,yields,qq)
        df=exp(-rr)
        last=0
        cumulative=0
        deterministic=model%sigma<1.e-100_dp .or. &
            (model%v0==0 .and. (model%theta==0 .or. model%kappa==0))
        do i=1,ne
            dt=nodes(i)-last
            growth(i)=rr(i)-qq(i)-cumulative
            cumulative=rr(i)-qq(i)
            last=nodes(i)
            substeps(i)=0
            if (dt==0) cycle
            nstep=1
            if (.not. deterministic) then
                multiple=ns*(dt/tmax)
                nstep=max(1,ceiling(multiple-16*epsilon(1._dp)*multiple))
            end if
            substeps(i)=nstep
            p(i)=setup(dt/nstep,model)
            if (active) then
                call prepare_jumps(dt,jumps,laws(i),ok)
                if (.not. ok) return
            end if
        end do
        nstep=sum(substeps)
        if (int(np,int64)*nstep>event_budget) return
        if (int(np,int64)*nc>2*event_budget) return
        if (tmax==0) np=1
        m=0
        s2=0
        mean=0
        m2=0
        index=0
        logspot=log(s)
        if (nd>0) then
            if (int(nt,int64)*ne>panel_budget .or. int(nt,int64)*nstep>event_budget) return
            if (int(max(nt,np),int64)*nd>2*event_budget) return
            if ((before .or. expiry_pre) .and. 3_int64*nt*ne>2*panel_budget) return
            allocate(spots(nt,ne),variances(nt,ne),y(nt),xs(nt),vs(nt),ys(nt),stat=st)
            if (st/=0) return
            if (before .or. expiry_pre) then
                allocate(pre_spots(nt,ne),stat=st)
                if (st/=0) return
            end if
            do h=1,nt
                call calendar_path(s,logspot,model%v0,substeps,p,growth,active,laws,h,key,index, &
                    training_diffusion,training_jumps,cash,state,pre,variance,ok)
                if (.not. ok) return
                spots(h,:)=state
                if (allocated(pre_spots)) pre_spots(h,:)=pre
                variances(h,:)=variance
            end do
            do c=1,nc
                if (schedule(c)%count==0) cycle
                next=slot(c)
                y=payoff_at(side(c),spots(:,next),k(c))
                if (expiry_pre) y=payoff_at(side(c),pre_spots(:,next),k(c))
                best_future=rr(next)
                b=schedule(c)%offset+1
                e=b+schedule(c)%count-1
                do u=e,b,-1
                    l=mapped(nc+u)
                    y=y*exp(rr(l)-rr(next))
                    next=l
                    zero_value(u)=k(c)*exp(rr(l)-best_future)
                    best_future=min(best_future,rr(l))
                    if (nodes(l)==0) then
                        immediate(c)=payoff_at(side(c),s,k(c))>sum(y)/nt
                        exit
                    end if
                    count_itm=0
                    do h=1,nt
                        if (spots(h,l)==0) cycle
                        at_exercise=spots(h,l)
                        if (before) at_exercise=pre_spots(h,l)
                        if (payoff_at(side(c),at_exercise,k(c))<=0) cycle
                        count_itm=count_itm+1
                        xs(count_itm)=spots(h,l)
                        vs(count_itm)=variances(h,l)
                        ys(count_itm)=y(h)
                    end do
                    if (count_itm>=6) policy(u)=fit_heston_continuation(xs(:count_itm),vs(:count_itm),ys(:count_itm))
                    do h=1,nt
                        at_exercise=spots(h,l)
                        if (before) at_exercise=pre_spots(h,l)
                        intrinsic=payoff_at(side(c),at_exercise,k(c))
                        if (calendar_stop(side(c),spots(h,l),variances(h,l),intrinsic,zero_value(u),policy(u))) &
                            y(h)=intrinsic
                    end do
                end do
            end do
            deallocate(spots,variances,y,xs,vs,ys)
            index=0
        end if
        do h=1,np
            call calendar_path(s,logspot,model%v0,substeps,p,growth,active,laws,h,key,index, &
                diffusion_domain,jump_domain,cash,state,pre,variance,ok)
            if (.not. ok) return
            total=0
            do c=1,nc
                if (immediate(c)) then
                    part=payoff_at(side(c),s,k(c))
                    early(c)=early(c)+1
                else
                    l=slot(c)
                    used_early=.false.
                    b=schedule(c)%offset+1
                    e=b+schedule(c)%count-1
                    do u=b,e
                        j=mapped(nc+u)
                        if (nodes(j)==0) cycle
                        at_exercise=state(j)
                        if (before) at_exercise=pre(j)
                        intrinsic=payoff_at(side(c),at_exercise,k(c))
                        if (.not. calendar_stop(side(c),state(j),variance(j),intrinsic,zero_value(u),policy(u))) cycle
                        l=j
                        used_early=.true.
                        early(c)=early(c)+1
                        exit
                    end do
                    if (used_early) then
                        part=df(l)*intrinsic
                    else
                        at_exercise=state(l)
                        if (expiry_pre) at_exercise=pre(l)
                        part=df(l)*payoff_at(side(c),at_exercise,k(c))
                    end if
                end if
                call accumulate(part,h,mean(c),m2(c))
                total=total+quantity(c)*part
            end do
            call accumulate(total,h,m,s2)
        end do
        do c=1,nc
            out%legs(c)=finish(mean(c),m2(c),np)
            out%legs(c)%early_exercise_fraction=real(early(c),dp)/np
        end do
        out%position=finish(m,s2,np)
        if (tmax>0) out%pricing_paths=np
        out%simulation_steps=nstep
        out%expiry_count=count(is_expiry)
        out%event_count=ne
        out%training_paths=nt
    end function price_calendar

    pure subroutine calendar_path(s,logspot,v0,substeps,p,growth,active,laws,h,key,index, &
        diff_domain,jump_domain,cash,state,pre,variance,ok)
        real(dp), intent(in) :: s,logspot,v0,growth(:),cash(:)
        integer, intent(in) :: substeps(:),h
        type(step_parameters), intent(in) :: p(:)
        logical, intent(in) :: active
        type(jump_law), intent(in) :: laws(:)
        integer(int64), intent(in) :: key,diff_domain,jump_domain
        integer(int64), intent(inout) :: index
        real(dp), intent(out) :: state(:),pre(:),variance(:)
        logical, intent(out) :: ok
        real(dp) :: v,vn,dx,zs,zv,spot
        integer :: i,j,branch,ne
        logical :: absorbed
        ne=size(substeps)
        spot=logspot
        v=v0
        absorbed=.false.
        do i=1,ne
            if (absorbed) then
                index=index+substeps(i)
                state(i)=0
                pre(i)=0
                variance(i)=v
                cycle
            end if
            if (substeps(i)==0) then
                state(i)=s
                pre(i)=s
                variance(i)=v
                cycle
            end if
            do j=1,substeps(i)
                call counter_pair(index,diff_domain,key,zs,zv)
                index=index+1
                call evolve(v,zs,zv,p(i),vn,dx,branch,ok)
                if (.not. ok .or. vn>1.e6_dp) then
                    ok=.false.
                    return
                end if
                spot=spot+dx
                if (abs(spot)>140) then
                    ok=.false.
                    return
                end if
                v=vn
            end do
            spot=spot+growth(i)
            if (active) then
                call draw_log_jump(laws(i),int(h-1,int64)*ne+i-1,jump_domain,key,dx,ok)
                if (.not. ok) return
                spot=spot+dx
            end if
            if (abs(spot)>140) then
                ok=.false.
                return
            end if
            state(i)=exp(spot)
            pre(i)=state(i)
            if (cash(i)>0) then
                call cash_decision_spots(exp(spot),cash(i),.true.,pre(i),state(i))
                absorbed=state(i)==0
                if (.not. absorbed) spot=log(state(i))
            end if
            variance(i)=v
        end do
        ok=.true.
    end subroutine calendar_path

    pure elemental logical function calendar_stop(side,spot,variance,intrinsic,zero_value,fit) result(take)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,variance,intrinsic,zero_value
        type(heston_continuation_fit), intent(in) :: fit
        if (spot==0) then
            take=intrinsic>merge(zero_value,0._dp,side==qf_put)
        else
            take=exercise_heston(spot,variance,intrinsic,fit)
        end if
    end function calendar_stop

    pure elemental subroutine accumulate(x,n,mean,m2)
        real(dp), intent(in) :: x
        integer, intent(in) :: n
        real(dp), intent(inout) :: mean,m2
        real(dp) :: delta
        delta=x-mean
        mean=mean+delta/n
        m2=m2+delta*(x-mean)
    end subroutine accumulate

    pure elemental function finish(mean,m2,n) result(value)
        real(dp), intent(in) :: mean,m2
        integer, intent(in) :: n
        type(calendar_mc_value) :: value
        real(dp) :: se
        se=0
        if (n>1) se=sqrt(max(0._dp,m2)/n/(n-1))
        value=calendar_mc_value(mean,se,mean-1.96_dp*se,mean+1.96_dp*se,qf_ok)
    end function finish
end module qf_sv_mc_calendar
