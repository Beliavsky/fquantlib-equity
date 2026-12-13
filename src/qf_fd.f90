module qf_fd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid
    use qf_payoff, only: payoff_at
    use qf_cash, only: cash_dividends,make_cash_dividends,cash_event_grid,cash_boundary,apply_cash_jump
    use qf_tridiagonal, only: solve_policy_tridiagonal,solve_variable_policy_tridiagonal
    use qf_fd_mesh, only: concentrated_log_grid,local_generator
    use qf_discount, only: forward_path,curve_status_name
    use qf_fd_schedule, only: valid_forward_path,merge_curve_events,curve_boundary,scheduled_boundary
    use qf_variance_clock, only: variance_path,valid_variance_path,make_day_variance_clock
    use qf_exercise, only: exercise_schedule,exercise_event_grid,make_exercise_schedule,make_business_day_exercise
    implicit none
    private
    integer, parameter, public :: fd_bad_grid = 13, fd_no_convergence = 14, fd_invalid_local_vol = 64
    integer, parameter, public :: fd_max_space = 4096, fd_max_time = 16384
    type, public :: fd_result
        real(dp) :: price, delta, gamma
        integer :: status
        logical :: one_sided_drift, extra_implicit
        integer :: max_policy_iterations
    end type fd_result
    public :: variance_path,make_day_variance_clock
    public :: exercise_schedule,make_exercise_schedule,make_business_day_exercise
    public :: finite_difference_price, local_vol_fd_price, local_vol_function
    public :: local_vol_fd_price_with_context,local_vol_context_function
    public :: fd_status_name, cash_dividends, make_cash_dividends
    abstract interface
        pure function local_vol_function(time,spot) result(vol)
            import dp
            real(dp), intent(in) :: time,spot
            real(dp) :: vol
        end function local_vol_function
        pure function local_vol_context_function(time,spot,context) result(vol)
            import dp
            real(dp), intent(in) :: time,spot,context(:,:)
            real(dp) :: vol
        end function local_vol_context_function
    end interface
contains
    pure elemental function finite_difference_price(side,s,k,t,r,q,vol,space_steps,time_steps, &
        american,domain_sd,dividends,concentrated,rate_path,yield_path,exercise,variance_clock,escrowed, &
        exercise_before_cash) result(out)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,vol
        logical, intent(in), optional :: american,concentrated,escrowed,exercise_before_cash
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        type(fd_result) :: out

        out = fd_price_impl(side,s,k,t,r,q,vol,space_steps,time_steps,american,domain_sd,dividends, &
            concentrated,rate_path,yield_path,exercise,variance_clock,escrowed=escrowed,exercise_before_cash=exercise_before_cash)
    end function finite_difference_price

    pure function local_vol_fd_price(side,s,k,t,r,q,local_volatility,mesh_vol,space_steps,time_steps, &
        american,domain_sd,dividends,concentrated,rate_path,yield_path,exercise, &
        exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,mesh_vol
        procedure(local_vol_function) :: local_volatility
        logical, intent(in), optional :: american,concentrated
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(fd_result) :: out

        out = fd_price_impl(side,s,k,t,r,q,mesh_vol,space_steps,time_steps,american,domain_sd,dividends, &
            concentrated,rate_path,yield_path,exercise,local_volatility=local_volatility, &
            exercise_before_cash=exercise_before_cash,expiry_before_cash=expiry_before_cash)
    end function local_vol_fd_price

    pure function local_vol_fd_price_with_context(side,s,k,t,r,q,local_volatility,context,mesh_vol,space_steps,time_steps, &
        american,domain_sd,dividends,concentrated,rate_path,yield_path,exercise, &
        exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,mesh_vol,context(:,:)
        procedure(local_vol_context_function) :: local_volatility
        logical, intent(in), optional :: american,concentrated
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash
        type(fd_result) :: out

        out = fd_price_impl(side,s,k,t,r,q,mesh_vol,space_steps,time_steps,american,domain_sd,dividends, &
            concentrated,rate_path,yield_path,exercise,context_volatility=local_volatility,context=context, &
            exercise_before_cash=exercise_before_cash,expiry_before_cash=expiry_before_cash)
    end function local_vol_fd_price_with_context

    pure function fd_price_impl(side,s,k,t,r,q,vol,space_steps,time_steps, &
        american,domain_sd,dividends,concentrated,rate_path,yield_path,exercise,variance_clock, &
        local_volatility,context_volatility,context,exercise_before_cash,expiry_before_cash,escrowed) result(out)
        integer, intent(in) :: side,space_steps,time_steps
        real(dp), intent(in) :: s,k,t,r,q,vol
        logical, intent(in), optional :: american,concentrated
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        procedure(local_vol_function), optional :: local_volatility
        procedure(local_vol_context_function), optional :: context_volatility
        real(dp), intent(in), optional :: context(:,:)
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash,escrowed
        type(fd_result) :: out
        real(dp) :: scale,spot_norm,strike_norm,stddev,width,dx,dt,drift,tau,newtau, &
            theta,nan,d1,d2,coverage,segment_start,segment_end,segment_dt,extreme,max_rate,hm,hp,slope_l,slope_r, &
            base_rate,base_yield,rate,yield,left_bc,right_bc,zero,span,local_vol
        real(dp) :: terminal_cash,option_spot,reserve_now,mesh_center
        logical :: before_cash,exercise_here,escrow
        real(dp), allocatable :: logstock(:),grid(:),values(:),obstacle(:),rhs(:),work(:),solution(:)
        logical, allocatable :: policy(:)
        real(dp), allocatable :: event_tau(:),amounts(:),post(:)
        real(dp), allocatable :: down_nodes(:),up_nodes(:),lower(:),upper(:)
        real(dp), allocatable :: nodes(:),rates(:),yields(:),jumps(:),weights(:),reserve(:)
        real(dp), allocatable :: exercise_tau(:),callback_spots(:)
        logical, allocatable :: exercise_at(:)
        logical :: early,ok,cluster,one_sided,use_curve,damp,bermudan,spot_dependent

        integer :: n,mid,i,j,istat,iters,nd,event,seg_steps,seg,nseg,last_step

        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = fd_result(nan,nan,nan,qf_invalid,.false.,.false.,0)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([s,k,t,r,q,vol]))) return
        if (min(s,k) < 1.e-100_dp .or. max(s,k) > 1.e100_dp) return
        if (t < 0 .or. t > 1.e6_dp .or. vol < 0 .or. vol > 1.e12_dp) return
        if (t > 0 .and. t < 1.e-16_dp) return
        spot_dependent = present(local_volatility) .or. present(context_volatility)
        if (spot_dependent .and. vol <= 0) return
        base_rate = r
        base_yield = q
        use_curve = .false.
        if (present(rate_path)) then
            if (.not. valid_forward_path(rate_path,t)) return
            use_curve = size(rate_path%rates) > 1
            if (size(rate_path%rates) == 1) base_rate = rate_path%rates(1)
        end if
        if (present(yield_path)) then
            if (.not. valid_forward_path(yield_path,t)) return
            use_curve = use_curve .or. size(yield_path%rates) > 1
            if (size(yield_path%rates) == 1) base_yield = yield_path%rates(1)
        end if
        if (max(abs(base_rate),abs(base_yield)) > 1.e6_dp) return
        if (max(abs(base_rate*t),abs(base_yield*t),abs((base_rate-base_yield)*t)) > 100) return
        if (space_steps < 16 .or. space_steps > fd_max_space .or. mod(space_steps,2) /= 0) return
        if (time_steps < 1 .or. time_steps > fd_max_time) return
        early = .true.
        bermudan = present(exercise) .and. .not. present(american)
        if (bermudan) early=.false.
        if (present(american)) early = american
        cluster = .false.
        if (present(concentrated)) cluster = concentrated
        coverage = 8
        if (present(domain_sd)) coverage = domain_sd
        if (.not. ieee_is_finite(coverage)) return
        if (coverage < 4 .or. coverage > 16) return
        scale = max(s,k)
        spot_norm = s/scale
        strike_norm = k/scale
        before_cash=.false.
        if (present(exercise_before_cash)) before_cash=exercise_before_cash
        call cash_event_grid(dividends,t,scale,event_tau,amounts,istat,allow_at_maturity=present(expiry_before_cash))
        if (istat /= qf_ok) return
        terminal_cash=0
        nd = size(event_tau)
        if (nd>0 .and. present(expiry_before_cash)) then
            if (event_tau(nd)==0) then
                if (.not. expiry_before_cash) terminal_cash=amounts(nd)
                nd=nd-1
                event_tau=event_tau(:nd)
                amounts=amounts(:nd)
            end if
        end if
        if (present(exercise)) then
            call exercise_event_grid(exercise,t,exercise_tau,istat)
            if (istat/=qf_ok) return
        else
            allocate(exercise_tau(0))
        end if
        if (present(variance_clock)) then
            if (.not. valid_variance_path(variance_clock,t)) return
        end if
        if (t==0) then
            out%price=payoff_at(side,s,k)
            out%status=qf_ok
            return
        end if
        escrow=.false.
        if (present(escrowed)) escrow=escrowed.and.nd>0
        use_curve = use_curve .or. present(exercise) .or. present(variance_clock) .or. terminal_cash>0 .or. escrow
        if (use_curve) then
            call merge_curve_events(t,base_rate,base_yield,rate_path,yield_path,event_tau,amounts,nodes,rates,yields,jumps,nseg, &
                exercise_tau,exercise_at,variance_clock,weights)
            jumps(0)=terminal_cash
        end if
        option_spot=s
        if (escrow) then
            ! Backward reserve in units of scale. QuantLib adjusts by the
            ! risk-free discount divided by the dividend-yield discount.
            allocate(reserve(0:nseg))
            reserve(0)=0
            do seg=1,nseg
                reserve(seg)=reserve(seg-1)*exp(-(rates(seg)-yields(seg))*(nodes(seg)-nodes(seg-1)))+jumps(seg)
            end do
            spot_norm=spot_norm-reserve(nseg)
            ! The risky part must be strictly positive.
            if (spot_norm<=0) return
            option_spot=scale*spot_norm
            if (option_spot<1.e-100_dp) return
            ! QuantLib uses pre-dividend spot on coincident decision dates.
            before_cash=.true.
            if (present(exercise_before_cash)) before_cash=exercise_before_cash
        else
            allocate(reserve(0:0))
        end if
        if (vol == 0) then
            ! On the deterministic path both stock models coincide.
            spot_norm=s/scale
            if (bermudan) then
                out%price = scale*scheduled_boundary(side,spot_norm,strike_norm,t,nseg,nodes,rates,yields,jumps, &
                        exercise_at,before_cash)
                if (exercise_at(nseg)) out%price=max(out%price,payoff_at(side,s,k))
            else if (use_curve) then
                out%price = scale*curve_boundary(side,spot_norm,strike_norm,early,t,nseg,nodes,rates,yields,jumps)
            else if (nd == 0) then
                out%price = cash_boundary(side,s,k,base_rate,base_yield,early,t,event_tau,amounts)
            else
                out%price = scale*cash_boundary(side,spot_norm,strike_norm,base_rate,base_yield,early,t,event_tau,amounts)
            end if
            out%status = qf_ok
            return
        end if

        n = space_steps
        mid = n/2
        dt = t/time_steps
        stddev = vol*sqrt(t)
        drift = base_rate-base_yield-vol*vol/2
        span = abs(drift*t)
        if (use_curve) then
            if (present(variance_clock)) then
                stddev=vol*sqrt(sum(weights(:nseg)*(nodes(1:nseg)-nodes(:nseg-1))))
            end if
            span=sum(abs(rates(:nseg)-yields(:nseg)-weights(:nseg)*vol*vol/2)*(nodes(1:nseg)-nodes(:nseg-1)))
        end if
        mesh_center = log(k/option_spot)
        extreme = abs(mesh_center)
        if (.not. escrow .and. (nd > 0 .or. terminal_cash>0)) &
            extreme = max(extreme,log((strike_norm+sum(amounts)+terminal_cash)/spot_norm))
        width = max(.025_dp,extreme+span+coverage*stddev)
        out%status = fd_bad_grid
        if (width > 100 .or. stddev < 1.e-12_dp .or. stddev > 32) return
        if (.not. use_curve .and. dt*max(0._dp,-base_rate) >= .5_dp) return
        dx = width/mid
        allocate(logstock(0:n),grid(0:n),values(0:n),obstacle(0:n),rhs(n-1),work(n-1), &
            solution(n-1),policy(n-1),post(0:n),down_nodes(n-1),up_nodes(n-1),lower(n-1),upper(n-1),stat=istat)
        if (istat /= 0) return
        if (cluster) then
            call concentrated_log_grid(width,mesh_center,logstock)
        else
            do i = 0,n
                logstock(i) = (i-mid)*dx
            end do
        end if
        if (spot_dependent) then
            callback_spots = s*exp(logstock(1:n-1))
        else if (.not. use_curve) then
            call fill_generator(base_rate-base_yield,vol,dx,logstock,cluster,down_nodes,up_nodes,out%one_sided_drift)
            max_rate = maxval(down_nodes+up_nodes+max(0._dp,base_rate))
        end if
        grid = spot_norm*exp(logstock)
        obstacle = payoff_at(side,grid,strike_norm)
        values = obstacle
        ! The terminal payoff is evaluated on the chosen side of the jump.
        if (terminal_cash>0) then
            values=payoff_at(side,max(0._dp,grid-terminal_cash),strike_norm)
            if (early) values=max(values,obstacle)
        end if
        tau = 0

        ! Partition at ex-dividend times, keeping each step at most dt.
        ! Restart damping at the terminal payoff and just after each jump
        ! in backward time, where the value function can have a new kink.
        if (.not. use_curve) nseg = nd+1
        rate = base_rate
        yield = base_yield
        do seg = 1,nseg
            event = nd+1-seg
            segment_start = tau
            segment_end = t
            damp = .true.
            seg_steps = time_steps
            if (use_curve) then
                segment_end = nodes(seg)
                rate = rates(seg)
                yield = yields(seg)
                seg_steps = max(1,ceiling((segment_end-segment_start)/dt))
                ! A curve knot does not introduce a payoff kink. Keep
                ! Rannacher damping for expiry and actual cash jumps.
                damp = seg == 1 .or. jumps(seg-1) > 0 .or. exercise_at(seg-1)
                if ((segment_end-segment_start)/seg_steps*max(0._dp,-rate) >= .5_dp) return
                if (.not. spot_dependent) then
                    local_vol=vol*sqrt(weights(seg))
                    call fill_generator(rate-yield,local_vol,dx,logstock,cluster,down_nodes,up_nodes,one_sided)
                    out%one_sided_drift = out%one_sided_drift .or. one_sided
                    max_rate = maxval(down_nodes+up_nodes+max(0._dp,rate))
                end if
            else
                if (event > 0) segment_end = event_tau(event)
                if (nd > 0) seg_steps = max(1,ceiling((segment_end-segment_start)/dt))
            end if
            segment_dt = (segment_end-segment_start)/seg_steps
            last_step = seg_steps
            if (damp) last_step = last_step+1
            do j = 1,last_step
                theta = .5_dp
                if (.not. damp) then
                    newtau = segment_start+j*segment_dt
                else if (j <= 2) then
                    newtau = segment_start+j*segment_dt/2
                    theta = 1
                else
                    newtau = segment_start+(j-1)*segment_dt
                end if
                if (j == last_step) newtau = segment_end
                if (newtau <= tau) cycle
                if (spot_dependent) then
                    ! QuantLib evaluates the local variance at each spot and
                    ! at the midpoint of the forward-time rollback interval.
                    call fill_local_generator(rate-yield,t-(tau+newtau)/2,callback_spots,local_volatility, &
                        dx,logstock,cluster,down_nodes,up_nodes,one_sided,ok,context_volatility,context)
                    if (.not. ok) then
                        out%status = fd_invalid_local_vol
                        return
                    end if
                    out%one_sided_drift = out%one_sided_drift .or. one_sided
                    max_rate = maxval(down_nodes+up_nodes+max(0._dp,rate))
                end if
                if (theta < 1 .and. (newtau-tau)*max_rate > 2) then
                    theta = min(1._dp,1-1/((newtau-tau)*max_rate))
                    out%extra_implicit = .true.
                end if
                reserve_now=0
                if (escrow) then
                    ! On this open interval, plus the post-exercise side of
                    ! its earlier endpoint, the reserve excludes jumps(seg).
                    reserve_now=reserve(seg-1)*exp(-(rate-yield)*(newtau-segment_start))
                    if (early) obstacle=payoff_at(side,grid+reserve_now,strike_norm)
                end if
                if (bermudan) then
                    left_bc = scheduled_boundary(side,grid(0)+reserve_now,strike_norm,newtau,seg,nodes,rates,yields,jumps, &
                        exercise_at,before_cash)
                    right_bc = scheduled_boundary(side,grid(n)+reserve_now,strike_norm,newtau,seg,nodes,rates,yields,jumps, &
                        exercise_at,before_cash)
                else if (use_curve) then
                    left_bc = curve_boundary(side,grid(0),strike_norm,early,newtau,seg,nodes,rates,yields,jumps)
                    right_bc = curve_boundary(side,grid(n),strike_norm,early,newtau,seg,nodes,rates,yields,jumps)
                else
                    left_bc = cash_boundary(side,grid(0),strike_norm,rate,base_yield,early,newtau, &
                        event_tau(event+1:),amounts(event+1:))
                    right_bc = cash_boundary(side,grid(n),strike_norm,rate,base_yield,early,newtau, &
                        event_tau(event+1:),amounts(event+1:))
                end if
                call advance_step(rate,early,cluster.or.spot_dependent,down_nodes,up_nodes, &
                    theta,newtau-tau,left_bc,right_bc, &
                    obstacle,values,rhs,work,solution,lower,upper,policy,iters,ok)
                if (.not. ok) then
                    out%status = fd_no_convergence
                    return
                end if
                out%max_policy_iterations = max(out%max_policy_iterations,iters)
                tau = newtau
            end do
            exercise_here=.false.
            if (bermudan) exercise_here=exercise_at(seg)
            if (escrow) then
                ! No jump/interpolation in X. Before the ex-date the
                ! exercisable full stock is X plus the entire pre-ex reserve.
                if (exercise_here .and. .not.before_cash) then
                    reserve_now=reserve(seg-1)*exp(-(rate-yield)*(segment_end-segment_start))
                    values=max(values,payoff_at(side,grid+reserve_now,strike_norm))
                else if (exercise_here .or. (early.and.jumps(seg)>0)) then
                    values=max(values,payoff_at(side,grid+reserve(seg),strike_norm))
                end if
                cycle
            end if
            if (exercise_here) then
                if (.not. before_cash .or. jumps(seg)==0) values=max(values,obstacle)
            end if
            if (use_curve) then
                if (jumps(seg) > 0) then
                    if (bermudan) then
                        zero=scheduled_boundary(side,0._dp,strike_norm,tau,seg,nodes,rates,yields,jumps,exercise_at,before_cash)
                        if (exercise_at(seg)) zero=max(zero,payoff_at(side,0._dp,strike_norm))
                    else
                        zero = curve_boundary(side,0._dp,strike_norm,early,tau,seg,nodes,rates,yields,jumps)
                    end if
                    call apply_cash_jump(side,grid,obstacle,strike_norm,rate,tau,jumps(seg), &
                        early.or.(exercise_here.and.before_cash),values,post,zero)
                end if
            else if (event > 0) then
                call apply_cash_jump(side,grid,obstacle,strike_norm,rate,tau,amounts(event),early,values,post)
            end if
        end do

        out%price = scale*values(mid)
        if (cluster) then
            hm = -logstock(mid-1)
            hp = logstock(mid+1)
            slope_l = (values(mid)-values(mid-1))/hm
            slope_r = (values(mid+1)-values(mid))/hp
            d1 = (hp*slope_l+hm*slope_r)/(hm+hp)
            d2 = 2*(slope_r-slope_l)/(hm+hp)
        else
            d1 = (values(mid+1)-values(mid-1))/(2*dx)
            d2 = ((values(mid+1)-values(mid))-(values(mid)-values(mid-1)))/dx**2
        end if
        out%delta = (scale/option_spot)*d1
        out%gamma = ((scale/option_spot)/option_spot)*(d2-d1)
        out%status = qf_ok
    end function fd_price_impl

    pure subroutine fill_generator(carry,vol,dx,logstock,cluster,down,up,one_sided)
        real(dp), intent(in) :: carry,vol,dx,logstock(0:)
        logical, intent(in) :: cluster
        real(dp), intent(out) :: down(:),up(:)
        logical, intent(out) :: one_sided
        real(dp) :: d,u
        logical :: fallback
        integer :: i

        one_sided = .false.
        if (cluster) then
            do i = 1,size(down)
                call local_generator(logstock(i)-logstock(i-1),logstock(i+1)-logstock(i),vol,carry, &
                    down(i),up(i),fallback)
                one_sided = one_sided .or. fallback
            end do
        else
            call uniform_generator(dx,vol,carry,d,u,one_sided)
            down = d
            up = u
        end if
    end subroutine fill_generator

    pure subroutine fill_local_generator(carry,time,spots,local_volatility,dx,logstock,cluster,down,up,one_sided,ok, &
        context_volatility,context)
        real(dp), intent(in) :: carry,time,spots(:),dx,logstock(0:)
        procedure(local_vol_function), optional :: local_volatility
        procedure(local_vol_context_function), optional :: context_volatility
        real(dp), intent(in), optional :: context(:,:)
        logical, intent(in) :: cluster
        real(dp), intent(out) :: down(:),up(:)
        logical, intent(out) :: one_sided,ok
        real(dp) :: vol
        logical :: fallback
        integer :: i

        ok = .false.
        one_sided = .false.
        do i = 1,size(spots)
            if (present(context_volatility)) then
                vol = context_volatility(time,spots(i),context)
            else
                vol = local_volatility(time,spots(i))
            end if
            if (.not. ieee_is_finite(vol)) return
            if (vol < 0 .or. vol > 1.e12_dp) return
            if (cluster) then
                call local_generator(logstock(i)-logstock(i-1),logstock(i+1)-logstock(i),vol,carry, &
                    down(i),up(i),fallback)
            else
                call uniform_generator(dx,vol,carry,down(i),up(i),fallback)
            end if
            one_sided = one_sided .or. fallback
        end do
        ok = .true.
    end subroutine fill_local_generator

    pure elemental subroutine uniform_generator(dx,vol,carry,d,u,one_sided)
        real(dp), intent(in) :: dx,vol,carry
        real(dp), intent(out) :: d,u
        logical, intent(out) :: one_sided
        real(dp) :: diff

        diff = (vol/dx)**2/2
        d = diff*exp(dx/2)/cosh(dx/2)-carry/(2*sinh(dx))
        u = diff*exp(-dx/2)/cosh(dx/2)+carry/(2*sinh(dx))
        one_sided = min(d,u) < 0
        if (one_sided) then
            d = max(0._dp,-carry)/(2*exp(-dx/2)*sinh(dx/2))
            u = max(0._dp,carry)/(2*exp(dx/2)*sinh(dx/2))
        end if
    end subroutine uniform_generator

    pure subroutine advance_step(r,early,cluster,down,up,theta,dt,left_bc,right_bc,obstacle,v,rhs,work, &
        solution,lower,upper,policy,iters,ok)
        real(dp), intent(in) :: r,down(:),up(:),theta,dt,left_bc,right_bc,obstacle(0:)
        logical, intent(in) :: early,cluster
        real(dp), intent(inout) :: v(0:)
        real(dp), intent(out) :: rhs(:),work(:),solution(:),lower(:),upper(:)
        logical, intent(out) :: policy(:),ok
        integer, intent(out) :: iters
        real(dp) :: diag,b,resid,gap,err
        integer :: n,i

        n = ubound(v,1)
        b = (1-theta)*dt
        if (cluster) then
            do i = 1,n-1
                diag = 1+theta*dt*(down(i)+up(i)+r)
                lower(i) = -theta*dt*down(i)/diag
                upper(i) = -theta*dt*up(i)/diag
                rhs(i) = ((1-b*(down(i)+up(i)+r))*v(i)+b*(down(i)*v(i-1)+up(i)*v(i+1)))/diag
            end do
        else
            diag = 1+theta*dt*(down(1)+up(1)+r)
            lower = -theta*dt*down(1)/diag
            upper = -theta*dt*up(1)/diag
            do i = 1,n-1
                rhs(i) = ((1-b*(down(1)+up(1)+r))*v(i)+b*(down(1)*v(i-1)+up(1)*v(i+1)))/diag
            end do
        end if
        v(0) = left_bc
        v(n) = right_bc
        rhs(1) = rhs(1)-lower(1)*left_bc
        rhs(n-1) = rhs(n-1)-upper(n-1)*right_bc
        if (.not. early) then
            policy = .false.
            call solve_rows(cluster,lower,upper,rhs,obstacle(1:n-1),policy,solution,work,ok)
            if (ok) v(1:n-1) = solution
            iters = 0
            return
        end if

        ! Solve the discrete linear complementarity problem, not a single
        ! unconstrained solve followed by clipping at the payoff.
        do iters = 1,n+2
            do i = 1,n-1
                resid = v(i)-rhs(i)
                if (i > 1) resid = resid+lower(i)*v(i-1)
                if (i < n-1) resid = resid+upper(i)*v(i+1)
                gap = v(i)-obstacle(i)
                policy(i) = gap <= resid
            end do
            call solve_rows(cluster,lower,upper,rhs,obstacle(1:n-1),policy,solution,work,ok)
            if (.not. ok) return
            v(1:n-1) = solution
            err = 0
            do i = 1,n-1
                resid = v(i)-rhs(i)
                if (i > 1) resid = resid+lower(i)*v(i-1)
                if (i < n-1) resid = resid+upper(i)*v(i+1)
                gap = v(i)-obstacle(i)
                err = max(err,abs(min(resid,gap))/max(1.e-10_dp,abs(v(i)),abs(rhs(i)),obstacle(i)))
            end do
            if (err <= 128*epsilon(err)) return
        end do
        ok = .false.
    end subroutine advance_step

    pure subroutine solve_rows(cluster,lower,upper,rhs,obstacle,policy,solution,work,ok)
        logical, intent(in) :: cluster,policy(:)
        real(dp), intent(in) :: lower(:),upper(:),rhs(:),obstacle(:)
        real(dp), intent(out) :: solution(:),work(:)
        logical, intent(out) :: ok
        if (cluster) then
            call solve_variable_policy_tridiagonal(lower,upper,rhs,obstacle,policy,solution,work,ok)
        else
            call solve_policy_tridiagonal(lower(1),upper(1),rhs,obstacle,policy,solution,work,ok)
        end if
    end subroutine solve_rows

    pure function fd_status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(fd_bad_grid)
            name = 'unsupported_fd_grid'
        case(fd_no_convergence)
            name = 'fd_no_convergence'
        case(fd_invalid_local_vol)
            name = 'invalid_local_volatility'
        case default
            name = curve_status_name(status)
        end select
    end function fd_status_name
end module qf_fd
