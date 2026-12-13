! ADI stages adapted from QuantLib v1.41 hundsdorferscheme.cpp.
! Copyright (C) 2008 Andreas Gaida, Ralph Schreyer, and Klaus Spanderen.
! See licenses/quantlib-heston-fd.txt.
! SLV operator adapted from QuantLib 1.41 fdmhestonop.cpp; see licenses/quantlib-heston-slv.txt.
module qf_heston_fd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_invalid,qf_ok,qf_expired,qf_no_convergence
    use qf_heston, only: heston_parameters,bates_jumps
    use qf_bates_jump_grid, only: bates_jump_grid,build_jump_grid,add_jump_generator,jump_operator_rate
    use qf_cash, only: cash_dividends,make_cash_dividends,cash_event_grid,cash_boundary,apply_cash_jump
    use qf_exercise, only: exercise_schedule,make_exercise_schedule,make_business_day_exercise,exercise_event_grid
    use qf_variance_clock, only: variance_path,make_day_variance_clock,valid_variance_path,variance_years
    use qf_discount, only: forward_path
    use qf_fd_schedule, only: merge_curve_events,scheduled_boundary,curve_boundary,valid_forward_path,max_discount_exponent
    use qf_heston_leverage, only: heston_leverage_surface, valid_heston_leverage, unit_heston_leverage, &
                                  max_heston_leverage, heston_leverage_value
    implicit none
    private
    real(dp), parameter :: hv_theta = 0.5_dp+sqrt(3._dp)/6
    integer, parameter, public :: sv_greeks_ok=0, sv_greeks_exercise_boundary=1, sv_greeks_unavailable=2
    type, public :: heston_fd_result
        real(dp) :: price, spot_min, spot_max, variance_max
        integer :: status, spot_steps, variance_steps, time_steps
        real(dp) :: delta=0._dp, gamma=0._dp
        integer :: greeks_status=sv_greeks_unavailable
        real(dp) :: initial_vega=0._dp
        integer :: initial_vega_status=sv_greeks_unavailable
    end type heston_fd_result
    ! Only a strip call retains the solved normalized grid. Existing
    ! scalar calls sample it in place and do not retain or copy it.
    type :: sv_grid
        real(dp), allocatable :: x(:),v(:),u(:,:),payoff(:)
        real(dp) :: int_r,int_q,cap_exponent
        logical :: floor_european,exercise_now,early,scheduled,use_curve
    end type sv_grid
    public :: heston_slv_fd_price,heston_slv_fd_price_strip
    public :: heston_fd_price,bates_fd_price,heston_fd_price_strip,bates_fd_price_strip
    public :: cash_dividends,make_cash_dividends
    public :: exercise_schedule,make_exercise_schedule,make_business_day_exercise
    public :: variance_path,make_day_variance_clock,forward_path
contains
    pure elemental function heston_slv_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,leverage, &
                                                spot_steps,variance_steps,time_steps,domain_scale,exercise) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_leverage_surface), intent(in) :: leverage
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(exercise_schedule), intent(in), optional :: exercise
        type(heston_fd_result) :: out
        if (unit_heston_leverage(leverage)) then
            out=heston_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,spot_steps=spot_steps, &
                                variance_steps=variance_steps,time_steps=time_steps,domain_scale=domain_scale,exercise=exercise)
        else
            call jump_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,out,spot_steps=spot_steps, &
                               variance_steps=variance_steps,time_steps=time_steps,domain_scale=domain_scale, &
                               exercise=exercise,leverage=leverage)
        end if
    end function heston_slv_fd_price

    pure subroutine heston_slv_fd_price_strip(side,spot,strikes,maturity,rate,dividend_yield,model,leverage,out, &
                                              spot_steps,variance_steps,time_steps,domain_scale,exercise)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strikes(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_leverage_surface), intent(in) :: leverage
        type(heston_fd_result), intent(out) :: out(:)
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(exercise_schedule), intent(in), optional :: exercise
        if (unit_heston_leverage(leverage)) then
            call heston_fd_price_strip(side,spot,strikes,maturity,rate,dividend_yield,model,out,spot_steps=spot_steps, &
                                       variance_steps=variance_steps,time_steps=time_steps,domain_scale=domain_scale, &
                                       exercise=exercise)
        else
            call jump_fd_strip(side,spot,strikes,maturity,rate,dividend_yield,model,out,spot_steps=spot_steps, &
                               variance_steps=variance_steps,time_steps=time_steps,domain_scale=domain_scale, &
                               exercise=exercise,leverage=leverage)
        end if
    end subroutine heston_slv_fd_price_strip

    pure elemental function heston_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,american, &
                                            spot_steps,variance_steps,time_steps,domain_scale,dividends, &
                                            exercise,exercise_before_cash,variance_clock,rate_path,yield_path) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        logical, intent(in), optional :: american
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cash_dividends), intent(in), optional :: dividends
        type(exercise_schedule), intent(in), optional :: exercise
        logical, intent(in), optional :: exercise_before_cash
        type(variance_path), intent(in), optional :: variance_clock
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(heston_fd_result) :: out
        call jump_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,out,american=american, &
                            spot_steps=spot_steps,variance_steps=variance_steps,time_steps=time_steps, &
                            domain_scale=domain_scale,dividends=dividends,exercise=exercise, &
                            exercise_before_cash=exercise_before_cash,variance_clock=variance_clock, &
                            rate_path=rate_path,yield_path=yield_path)
    end function heston_fd_price

    pure elemental function bates_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,jumps,american, &
                                            spot_steps,variance_steps,time_steps,domain_scale,dividends,jump_order, &
                                            exercise,exercise_before_cash,variance_clock,rate_path,yield_path) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        logical, intent(in), optional :: american
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cash_dividends), intent(in), optional :: dividends
        type(bates_jumps), intent(in) :: jumps
        integer, intent(in), optional :: jump_order
        type(exercise_schedule), intent(in), optional :: exercise
        logical, intent(in), optional :: exercise_before_cash
        type(variance_path), intent(in), optional :: variance_clock
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(heston_fd_result) :: out
        call jump_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,out,jumps,american, &
                            spot_steps,variance_steps,time_steps,domain_scale,dividends,jump_order,exercise, &
                            exercise_before_cash,variance_clock,rate_path,yield_path)
    end function bates_fd_price

    pure subroutine heston_fd_price_strip(side,spot,strikes,maturity,rate,dividend_yield,model,out,american, &
                                          spot_steps,variance_steps,time_steps,domain_scale,exercise,variance_clock, &
                                          rate_path,yield_path,dividends,exercise_before_cash)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strikes(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_fd_result), intent(out) :: out(:)
        logical, intent(in), optional :: american
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        call jump_fd_strip(side,spot,strikes,maturity,rate,dividend_yield,model,out,american=american, &
                          spot_steps=spot_steps,variance_steps=variance_steps,time_steps=time_steps,domain_scale=domain_scale, &
                          exercise=exercise,variance_clock=variance_clock,rate_path=rate_path,yield_path=yield_path, &
                          dividends=dividends,exercise_before_cash=exercise_before_cash)
    end subroutine heston_fd_price_strip

    pure subroutine bates_fd_price_strip(side,spot,strikes,maturity,rate,dividend_yield,model,jumps,out,american, &
                                         spot_steps,variance_steps,time_steps,domain_scale,jump_order,exercise,variance_clock, &
                                         rate_path,yield_path,dividends,exercise_before_cash)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strikes(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        type(heston_fd_result), intent(out) :: out(:)
        logical, intent(in), optional :: american
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps,jump_order
        real(dp), intent(in), optional :: domain_scale
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        call jump_fd_strip(side,spot,strikes,maturity,rate,dividend_yield,model,out,jumps,american, &
                           spot_steps,variance_steps,time_steps,domain_scale,jump_order,exercise, &
                           variance_clock,rate_path,yield_path,dividends,exercise_before_cash)
    end subroutine bates_fd_price_strip

    pure subroutine jump_fd_strip(side,spot,strikes,maturity,rate,dividend_yield,model,out,jumps,american, &
                                  spot_steps,variance_steps,time_steps,domain_scale,jump_order,exercise,variance_clock, &
                                  rate_path,yield_path,dividends,exercise_before_cash,leverage)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strikes(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in), optional :: jumps
        type(heston_fd_result), intent(out) :: out(:)
        logical, intent(in), optional :: american
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps,jump_order
        real(dp), intent(in), optional :: domain_scale
        type(exercise_schedule), intent(in), optional :: exercise
        type(variance_path), intent(in), optional :: variance_clock
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(heston_leverage_surface), intent(in), optional :: leverage
        type(sv_grid) :: grid
        type(heston_fd_result) :: ref
        integer :: i,anchor,istat,blocksize,left,right,nx,nv,j
        integer, allocatable :: rows(:)
        real(dp), allocatable :: event_tau(:),amounts(:)
        type(heston_fd_result), allocatable :: batch(:)
        real(dp), allocatable :: strikes_valid(:)
        real(dp) :: nan,max_m,lo_eq,hi_eq
        real(dp) :: m(size(strikes))
        logical :: valid(size(strikes))

        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = heston_fd_result(nan,nan,nan,nan,qf_invalid,0,0,0,nan,nan,sv_greeks_unavailable, &
                               nan,sv_greeks_unavailable)
        if (size(strikes) /= size(out) .or. size(strikes) == 0) return
        if (.not. all(ieee_is_finite([spot,maturity]))) return
        if (spot < 1.e-60_dp .or. spot > 1.e60_dp .or. maturity < 0 .or. maturity > 10) return
        anchor = 0
        max_m = -1
        valid = .false.
        do i=1,size(strikes)
            if (.not. ieee_is_finite(strikes(i))) cycle
            if (strikes(i) < 1.e-60_dp .or. strikes(i) > 1.e60_dp) cycle
            m(i) = log(spot/strikes(i))
            if (maturity > 0 .and. abs(m(i)) > 3) cycle
            valid(i) = .true.
            if (abs(m(i)) > max_m) then
                max_m = abs(m(i))
                anchor = i
            end if
        end do
        if (anchor == 0) return
        if (present(exercise_before_cash) .and. .not. present(exercise)) return
        call cash_event_grid(dividends,maturity,spot,event_tau,amounts,istat)
        if (istat /= qf_ok) return
        if (present(leverage)) then
            if (.not.valid_heston_leverage(leverage)) return
        end if
        if (size(amounts)>0 .or. present(leverage)) then
            if (count(valid)==1) then
                call jump_fd_price(side,spot,strikes(anchor),maturity,rate,dividend_yield,model,out(anchor),jumps,american, &
                                   spot_steps,variance_steps,time_steps,domain_scale,dividends,jump_order,exercise, &
                                   exercise_before_cash,variance_clock,rate_path,yield_path,leverage=leverage)
                return
            end if
            nx=192
            nv=64
            if (present(spot_steps)) nx=spot_steps
            if (present(variance_steps)) nv=variance_steps
            if (nx<32 .or. nx>800 .or. nv<12 .or. nv>240) return
            ! Limit the number of simultaneously live PDE columns. All
            ! tiles still use the same domain, including a final short tile.
            blocksize=max(1,min(64,8000000/((nx+1)*(nv+1))))
            rows=pack([(i,i=1,size(strikes))],valid)
            strikes_valid=pack(strikes,valid)
            do left=1,size(rows),blocksize
                right=min(size(rows),left+blocksize-1)
                allocate(batch(right-left+1))
                batch=out(rows(left:right))
                call jump_fd_price(side,spot,spot,maturity,rate,dividend_yield,model,ref,jumps,american, &
                                   spot_steps,variance_steps,time_steps,domain_scale,dividends,jump_order,exercise, &
                                   exercise_before_cash,variance_clock,rate_path,yield_path, &
                                   cash_strikes=strikes_valid(left:right),cash_out=batch,cash_extent=max_m,leverage=leverage)
                do j=left,right
                    out(rows(j))=batch(j-left+1)
                    if ((ref%status==qf_ok .or. ref%status==qf_expired) .and. ref%time_steps==0) then
                        call jump_fd_price(side,spot,strikes_valid(j),maturity,rate,dividend_yield,model,out(rows(j)), &
                                           jumps,american,spot_steps,variance_steps,time_steps,domain_scale, &
                                           dividends,jump_order,exercise,exercise_before_cash,variance_clock,rate_path,yield_path, &
                                           leverage=leverage)
                    else if (out(rows(j))%status==qf_invalid) then
                        out(rows(j))=ref
                    end if
                end do
                deallocate(batch)
            end do
            return
        end if
        ! The width of the normalized grid is nondecreasing in |log(S/K)|
        ! with no cash dividends. The farthest valid strike sets the domain.
        call jump_fd_price(side,spot,strikes(anchor),maturity,rate,dividend_yield,model,ref,jumps,american, &
                           spot_steps,variance_steps,time_steps,domain_scale,jump_order=jump_order,exercise=exercise, &
                           variance_clock=variance_clock,rate_path=rate_path,yield_path=yield_path,grid=grid)
        if (.not. allocated(grid%x)) then
            if (ref%status == qf_expired .or. (ref%status == qf_ok .and. ref%time_steps == 0)) then
                ! Expiry and the absorbing zero-variance limit are scalar
                ! formulas; no PDE solves are done for any strike.
                do i=1,size(strikes)
                    if (.not. valid(i)) cycle
                    if (i == anchor) then
                        out(i) = ref
                    else
                        call jump_fd_price(side,spot,strikes(i),maturity,rate,dividend_yield,model,out(i),jumps,american, &
                                           spot_steps,variance_steps,time_steps,domain_scale,jump_order=jump_order, &
                                           exercise=exercise,variance_clock=variance_clock,rate_path=rate_path, &
                                           yield_path=yield_path)
                    end if
                end do
            else
                do i=1,size(strikes)
                    if (.not. valid(i)) cycle
                    out(i) = ref
                    if (ieee_is_finite(ref%spot_min)) out(i)%spot_min = (ref%spot_min/strikes(anchor))*strikes(i)
                    if (ieee_is_finite(ref%spot_max)) out(i)%spot_max = (ref%spot_max/strikes(anchor))*strikes(i)
                end do
            end if
            return
        end if
        lo_eq = exp(grid%x(0))
        hi_eq = exp(grid%x(ubound(grid%x,1)))
        do i=1,size(strikes)
            if (.not. valid(i)) cycle
            out(i) = ref
            out(i)%spot_min = strikes(i)*lo_eq
            out(i)%spot_max = strikes(i)*hi_eq
            call sample_grid(side,spot,strikes(i),m(i),model%v0,grid%x,grid%v,grid%u,grid%payoff,grid%int_r,grid%int_q, &
                             grid%cap_exponent,grid%floor_european,grid%exercise_now,grid%early,grid%scheduled,&
                             grid%use_curve,out(i))
        end do
    end subroutine jump_fd_strip

    pure subroutine jump_fd_price(side,spot,strike,maturity,rate,dividend_yield,model,out,jumps,american, &
                                            spot_steps,variance_steps,time_steps,domain_scale,dividends,jump_order, &
                                            exercise,exercise_before_cash,variance_clock,rate_path,yield_path,grid, &
                                            cash_strikes,cash_out,cash_extent,leverage)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        logical, intent(in), optional :: american
        integer, intent(in), optional :: spot_steps,variance_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cash_dividends), intent(in), optional :: dividends
        type(bates_jumps), intent(in), optional :: jumps
        integer, intent(in), optional :: jump_order
        type(exercise_schedule), intent(in), optional :: exercise
        logical, intent(in), optional :: exercise_before_cash
        type(variance_path), intent(in), optional :: variance_clock
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(heston_fd_result), intent(out) :: out
        type(heston_leverage_surface), intent(in), optional :: leverage
        type(sv_grid), intent(out), optional :: grid
        real(dp), intent(in), optional :: cash_strikes(:),cash_extent
        type(heston_fd_result), intent(inout), optional :: cash_out(:)
        real(dp), allocatable :: lev(:)
        real(dp) :: lev_max, spot_var
        real(dp), allocatable :: panel(:,:,:),obstacles(:,:),remap_w(:),faces(:)
        integer, allocatable :: remap_i(:)
        logical, allocatable :: good(:)
        integer :: col,ncol
        real(dp) :: norm_k,extent,kink
        logical :: batch
        real(dp), allocatable :: x(:),v(:),equity(:),payoff(:),wx(:,:),wv(:,:),ax(:,:,:),av(:,:),cx(:,:,:),cv(:,:)
        real(dp), allocatable :: u(:,:),predictor(:,:),y(:,:),diff(:,:),op(:,:)
        real(dp) :: nan,m,hx,vs,vmax,xmax,dt,cdt,avg,decay,decay_gap,vmean,vsd,left,right,tau,p,expand,cap_exp
        real(dp), allocatable :: event_tau(:),amounts(:),post(:)
        real(dp) :: basic_dt,segment_start,segment_end
        integer :: nx,nv,nt,i,j,k,evt,nsteps,istat,nd
        logical :: early,ok,with_jumps
        real(dp) :: compensate,lambda
        integer :: jq
        type(bates_jump_grid) :: jump_grid
        real(dp), allocatable :: ex_tau(:),nodes(:),rates(:),yields(:),cash(:),weights(:)
        logical, allocatable :: exercises(:)
        logical :: scheduled,before,decision,pre_event,project,exercise_now,use_clock,merged,absorbed
        real(dp) :: cash_at,zero,diff_time,clock_weight,prior_weight
        integer :: nseg,seg
        type(forward_path), allocatable :: active_rate,active_yield
        real(dp) :: base_r,base_q,cur_r,cur_q,prev_r,prev_q,int_r,int_q,carry_span,jump_span,rate_budget
        logical :: use_curve

        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out = heston_fd_result(nan,nan,nan,nan,qf_invalid,0,0,0,nan,nan,sv_greeks_unavailable, &
                               nan,sv_greeks_unavailable)
        if (present(leverage)) then
            if (.not.valid_heston_leverage(leverage)) return
        end if
        if (side /= qf_put .and. side /= qf_call) return
        if (.not. all(ieee_is_finite([spot,strike,maturity,rate,dividend_yield,model%v0,model%theta, &
                                    model%kappa,model%sigma,model%rho]))) return
        if (min(spot,strike) < 1e-60_dp .or. max(spot,strike) > 1e60_dp) return
        if (maturity < 0 .or. maturity > 10) return
        call prepare_carry(rate_path,maturity,rate,active_rate,base_r,ok)
        if (.not. ok) return
        call prepare_carry(yield_path,maturity,dividend_yield,active_yield,base_q,ok)
        if (.not. ok) return
        use_curve = allocated(active_rate) .or. allocated(active_yield)
        if (min(model%v0,model%theta,model%kappa,model%sigma) < 0) return
        if (max(model%v0,model%theta) > 2 .or. model%sigma > 3 .or. model%kappa > 20 .or. abs(model%rho) >= 1) return
        with_jumps = .false.
        compensate = 0
        lambda = 0
        jq = 32
        if (present(jump_order)) jq = jump_order
        if (jq /= 16 .and. jq /= 32 .and. jq /= 64) return
        if (present(jumps)) then
            if (.not. all(ieee_is_finite([jumps%intensity,jumps%log_mean,jumps%log_stddev]))) return
            if (jumps%intensity < 0 .or. jumps%intensity > 20 .or. abs(jumps%log_mean) > 1.5_dp) return
            if (jumps%log_stddev < 0 .or. jumps%log_stddev > 1.5_dp .or. jumps%intensity*maturity > 12) return
            with_jumps = jumps%intensity > 0 .and. (jumps%log_mean /= 0 .or. jumps%log_stddev /= 0)
            if (with_jumps) then
                compensate = jump_operator_rate(jumps)
                lambda = jumps%intensity
            end if
        end if
        call cash_event_grid(dividends,maturity,strike,event_tau,amounts,istat)
        if (istat /= qf_ok) return
        nd = size(event_tau)
        batch = present(cash_strikes)
        ncol = 1
        if (batch) ncol=size(cash_strikes)
        scheduled = .false.
        before = .false.
        if (present(exercise_before_cash)) then
            if (.not. present(exercise)) return
            before = exercise_before_cash
        end if
        if (present(exercise)) then
            if (present(american)) return
            call exercise_event_grid(exercise,maturity,ex_tau,istat)
            if (istat /= qf_ok) return
            scheduled = size(ex_tau) > 0
        end if
        use_clock = .false.
        diff_time = maturity
        absorbed = model%v0 == 0 .and. (model%theta == 0 .or. model%kappa == 0)
        if (present(variance_clock)) then
            if (.not. valid_variance_path(variance_clock,maturity)) return
            use_clock = .not. absorbed .and. any(variance_clock%weights /= 1._dp)
            if (use_clock) then
                diff_time = variance_years(variance_clock)
                if (diff_time <= 0 .or. diff_time > 10) return
            end if
        end if
        if (maturity == 0) then
            out%price = max(0._dp,real(side,dp)*(spot-strike))
            out%status = qf_expired
            out%initial_vega = 0
            out%initial_vega_status = sv_greeks_ok
            if (spot /= strike) then
                out%delta = merge(real(side,dp),0._dp,out%price > 0)
                out%gamma = 0
                out%greeks_status = sv_greeks_ok
            end if
            return
        end if
        m = log(spot/strike)
        if (abs(m) > 3._dp .or. maturity < 1e-6_dp) return
        early = .false.
        if (present(american)) early = american
        nx = 192
        nv = 64
        nt = 240
        expand = 1
        if (present(spot_steps)) nx = spot_steps
        if (present(variance_steps)) nv = variance_steps
        if (present(time_steps)) nt = time_steps
        if (present(domain_scale)) expand = domain_scale
        if (.not. ieee_is_finite(expand)) return
        if (nx < 32 .or. nx > 800 .or. mod(nx,2) /= 0 .or. nv < 12 .or. nv > 240) return
        if (nt < 16 .or. nt > 3000 .or. expand < 1._dp .or. expand > 2._dp) return
        out%spot_steps = nx
        out%variance_steps = nv
        out%time_steps = nt
        out%status = qf_no_convergence
        exercise_now = .false.
        nseg = nd+1
        merged = scheduled .or. use_clock .or. use_curve
        int_r = base_r*maturity
        int_q = base_q*maturity
        carry_span = abs(base_r-base_q)*maturity
        rate_budget = abs(base_r)*maturity
        if (merged) then
            if (.not. allocated(ex_tau)) allocate(ex_tau(0))
            if (use_clock) then
                call merge_curve_events(maturity,base_r,base_q,active_rate,active_yield,event_tau,amounts, &
                                        nodes=nodes,rates=rates,yields=yields,cash=cash,n=nseg,exercise_tau=ex_tau, &
                                        exercises=exercises,variance_clock=variance_clock,weights=weights)
            else
                call merge_curve_events(maturity,base_r,base_q,active_rate,active_yield,event_tau,amounts, &
                                        nodes=nodes,rates=rates,yields=yields,cash=cash,n=nseg, &
                                        exercise_tau=ex_tau,exercises=exercises,weights=weights)
            end if
            exercise_now = exercises(nseg)
            if (any(nodes(1:nseg) <= nodes(0:nseg-1))) return
            if (use_curve) then
                int_r = sum(rates(:nseg)*(nodes(1:nseg)-nodes(:nseg-1)))
                int_q = sum(yields(:nseg)*(nodes(1:nseg)-nodes(:nseg-1)))
                carry_span = sum(abs(rates(:nseg)-yields(:nseg))*(nodes(1:nseg)-nodes(:nseg-1)))
                rate_budget = sum(abs(rates(:nseg))*(nodes(1:nseg)-nodes(:nseg-1)))
            end if
        end if
        if (.not. with_jumps .and. absorbed) then
            if (scheduled) then
                out%price = strike*scheduled_boundary(side,spot/strike,1._dp,maturity,nseg,nodes,rates,yields, &
                                                      cash,exercises,before)
                if (exercise_now) out%price = max(out%price,max(0._dp,real(side,dp)*(spot-strike)))
            else if (use_curve) then
                out%price = strike*curve_boundary(side,spot/strike,1._dp,early,maturity,nseg,nodes,rates,yields,cash)
            else if (nd == 0) then
                out%price = strike*boundary(side,spot/strike,maturity,base_r,base_q,early)
            else
                out%price = strike*cash_boundary(side,spot/strike,1._dp,base_r,base_q,early, &
                                                  maturity,event_tau,amounts)
            end if
            out%status = qf_ok
            out%spot_steps = 0
            out%variance_steps = 0
            out%time_steps = 0
            return
        end if

        ! Strike-normalized price and x=log(S/K). Approximate CIR variance
        ! moments choose the finite variance domain; no Feller restriction.
        decay = exp(-model%kappa*diff_time)
        if (model%kappa*diff_time < 1e-4_dp) then
            p = model%kappa*diff_time
            decay_gap = diff_time*(1-p*(.5_dp-p/6))
        else
            decay_gap = (1-decay)/model%kappa
        end if
        avg = model%theta+(model%v0-model%theta)*decay_gap/diff_time
        vmean = model%theta+(model%v0-model%theta)*decay
        vsd = model%sigma*sqrt(max(0._dp,model%v0*decay*decay_gap+.5_dp*model%theta*(1-decay)*decay_gap))
        vmax = expand*max(.14_dp,2*model%v0,2*model%theta,max(model%v0,vmean)+10*vsd)
        extent=abs(m)
        if (batch) extent=cash_extent
        lev_max=1
        if (present(leverage)) lev_max=max_heston_leverage(leverage)
        spot_var=avg*diff_time
        if (present(leverage)) spot_var=spot_var*lev_max**2
        xmax = expand*max(1.0_dp,extent+.65_dp,6.5_dp*sqrt(max(0._dp,spot_var)) &
                           +.5_dp*spot_var+carry_span)
        if (with_jumps) then
            jump_span = abs(base_r-base_q-compensate+lambda*jumps%log_mean)*maturity
            if (use_curve) jump_span = sum(abs(rates(:nseg)-yields(:nseg)-compensate+lambda*jumps%log_mean) &
                                          *(nodes(1:nseg)-nodes(:nseg-1)))
            xmax=max(xmax,expand*(extent+abs(jumps%log_mean)+3*jumps%log_stddev+.45_dp), &
                expand*(5.5_dp*sqrt(avg*diff_time+maturity*lambda*(jumps%log_mean**2+jumps%log_stddev**2)) &
                + jump_span))
        end if
        if (nd > 0) then
            xmax = max(xmax,expand*(.75_dp+log(1+sum(amounts))), &
                            expand*(extent+.65_dp+min(4._dp,1.5_dp*sum(amounts)/exp(m))))
            allocate(post(0:nx))
        end if
        ! Do not build very broad grids that cannot resolve the spot region
        ! at the current limits. These extremes are outside this FD engine.
        if (xmax > 32 .or. vmax > 100) return
        hx = asinh(xmax/.35_dp)
        vs = max(.006_dp,.25_dp*max(model%v0,avg))
        allocate(x(0:nx),equity(0:nx),payoff(0:nx),v(0:nv),wx(3,0:nx),wv(3,0:nv))
        do i=0,nx
            x(i) = .35_dp*sinh(hx*(real(2*i,dp)/nx-1))
        end do
        do j=0,nv
            v(j) = vs*sinh(asinh(vmax/vs)*real(j,dp)/nv)
        end do
        equity = exp(x)
        if (present(leverage)) allocate(lev(0:nx))
        if (with_jumps) call build_jump_grid(equity,jumps,jq,jump_grid)
        payoff = max(0._dp,real(side,dp)*(equity-1))
        out%spot_min = strike*equity(0)
        out%spot_max = strike*equity(nx)
        out%variance_max = v(nv)
        basic_dt = maturity/nt
        ! The jump generator is explicit. Keep lambda*dt small, even
        ! when a coarse grid was requested or there are cash substeps.
        if (with_jumps) then
            nt = max(nt,ceiling(lambda*maturity/.15_dp))
            basic_dt = maturity/nt
        end if
        allocate(ax(3,0:nx,0:nv),av(3,0:nv),cx(2,0:nx,0:nv),cv(2,0:nv))
        ax = 0
        av = 0
        wx = 0
        wv = 0
        do i=1,nx-1
            call first_weights(x(i)-x(i-1),x(i+1)-x(i),wx(:,i))
        end do
        do j=1,nv-1
            call first_weights(v(j)-v(j-1),v(j+1)-v(j),wv(:,j))
        end do

        allocate(u(0:nx,0:nv),predictor(0:nx,0:nv),y(0:nx,0:nv),diff(0:nx,0:nv),op(0:nx,0:nv))
        u = spread(payoff,2,nv+1)
        ! Cell average at the payoff kink; the exercise obstacle remains
        ! the exact payoff, including at the strike.
        i=nx/2
        left = .5_dp*x(i-1)
        right = .5_dp*x(i+1)
        if (side == qf_call) then
            u(i,:) = (exp(right)-1-right)/(right-left)
        else
            u(i,:) = (-left+exp(left)-1)/(right-left)
        end if

        if (batch) then
            allocate(panel(0:nx,0:nv,ncol),obstacles(0:nx,ncol),good(ncol),faces(nx))
            allocate(remap_i(0:nx),remap_w(0:nx))
            faces=.5_dp*(x(:nx-1)+x(1:nx))
            good=.true.
            do col=1,ncol
                norm_k=cash_strikes(col)/strike
                obstacles(:,col)=max(0._dp,real(side,dp)*(equity-norm_k))
                panel(:,:,col)=spread(obstacles(:,col),2,nv+1)
                kink=log(norm_k)
                i=count(faces<=kink)
                if (i>0 .and. i<nx) panel(i,:,col)=cell_payoff(side,faces(i),faces(i+1),kink,norm_k)
            end do
        end if

        segment_start = 0
        out%time_steps = 0
        evt = nd
        prior_weight = -1
        prev_r = -1
        prev_q = -1
        do seg=1,nseg
            segment_end = maturity
            cash_at = 0
            decision = .false.
            clock_weight = 1
            cur_r = base_r
            cur_q = base_q
            if (merged) then
                segment_end = nodes(seg)
                clock_weight = weights(seg)
                cash_at = cash(seg)
                decision = exercises(seg)
                cur_r = rates(seg)
                cur_q = yields(seg)
            else if (evt > 0) then
                segment_end = event_tau(evt)
                cash_at = amounts(evt)
            end if
            pre_event = decision .and. cash_at > 0 .and. before
            nsteps = nt
            if (nd > 0 .or. merged) nsteps = max(1,ceiling((segment_end-segment_start)/basic_dt))
            if (use_clock) nsteps = max(nsteps,ceiling((segment_end-segment_start)*clock_weight/(diff_time/nt)))
            if (clock_weight /= prior_weight .or. cur_r /= prev_r .or. cur_q /= prev_q) then
                call fill_directions(x,v,cur_r,cur_q,model,compensate,clock_weight,ax,av)
                prior_weight = clock_weight
                prev_r = cur_r
                prev_q = cur_q
            end if
            dt = (segment_end-segment_start)/nsteps
            cdt = hv_theta*dt
            do j=0,nv
                call factor(ax(:,:,j),cdt,cx(:,:,j),ok)
                if (.not. ok) return
            end do
            call factor(av,cdt,cv,ok)
            if (.not. ok) return
            if (batch .and. cash_at>0) call cash_remap(equity,cash_at,remap_i,remap_w)
            do col=1,ncol
                norm_k=1
                if (batch) then
                    if (.not. good(col)) cycle
                    norm_k=cash_strikes(col)/strike
                    u=panel(:,:,col)
                    payoff=obstacles(:,col)
                end if
                do k=1,nsteps
                    tau = segment_start+k*dt
                    if (present(leverage)) then
                        lev=heston_leverage_value(leverage,maturity-tau+dt/2,strike*equity)
                        call fill_directions(x,v,cur_r,cur_q,model,compensate,clock_weight,ax,av,lev)
                        do j=0,nv
                            call factor(ax(:,:,j),cdt,cx(:,:,j),ok)
                            if (.not.ok) return
                        end do
                    end if
                    if (scheduled) then
                        left = scheduled_boundary(side,equity(0),norm_k,tau,seg,nodes,rates,yields,cash,exercises,before)
                        right = scheduled_boundary(side,equity(nx),norm_k,tau,seg,nodes,rates,yields,cash,exercises,before)
                    else if (use_curve) then
                        left = curve_boundary(side,equity(0),norm_k,early,tau,seg,nodes,rates,yields,cash)
                        right = curve_boundary(side,equity(nx),norm_k,early,tau,seg,nodes,rates,yields,cash)
                    else if (nd == 0) then
                        left = boundary(side,equity(0),tau,base_r,base_q,early)
                        right = boundary(side,equity(nx),tau,base_r,base_q,early)
                    else
                        ! Evolve to the post-dividend side of this event:
                        ! only later calendar dividends enter the boundary.
                        left = cash_boundary(side,equity(0),norm_k,base_r,base_q,early,tau, &
                                             event_tau(evt+1:),amounts(evt+1:))
                        right = cash_boundary(side,equity(nx),norm_k,base_r,base_q,early,tau, &
                                              event_tau(evt+1:),amounts(evt+1:))
                    end if
                    ! Hundsdorfer-Verwer predictor and corrector. The mixed term
                    ! is explicit; both directional sweeps use prefactored solves.
                    call apply_full(u,v,clock_weight*(model%rho*model%sigma),wx,wv,ax,av,op,lev)
                    if (with_jumps) call add_jump_generator(jump_grid,u,op)
                    predictor = u+dt*op
                    y = predictor
                    call sweep_x(y,u,ax,cx,cdt,left,right)
                    call sweep_v(y,u,av,cv,cdt)
                    diff = y-u
                    call apply_full(diff,v,clock_weight*(model%rho*model%sigma),wx,wv,ax,av,op,lev)
                    if (with_jumps) call add_jump_generator(jump_grid,diff,op)
                    predictor = predictor+.5_dp*dt*op
                    call sweep_x(predictor,y,ax,cx,cdt,left,right)
                    call sweep_v(predictor,y,av,cv,cdt)
                    u = predictor
                    project = early .or. (k==nsteps .and. decision .and. .not. pre_event)
                    if (project) then
                        do j=0,nv
                            u(:,j) = max(u(:,j),payoff)
                        end do
                    end if
                    ok=all(ieee_is_finite(u))
                    if (ok) ok=maxval(abs(u)) <= 10*max(1._dp,equity(nx))*exp(rate_budget)
                    if (.not. ok) exit
                end do
                if (.not. ok) then
                    if (.not. batch) return
                    good(col)=.false.
                    cycle
                end if
                if (cash_at > 0) then
                    if (batch) then
                        project=early .or. pre_event
                        if (scheduled) then
                            zero=scheduled_boundary(side,0._dp,norm_k,segment_end,seg,nodes,rates,yields,cash,exercises,before)
                            if (decision .and. .not. pre_event .and. side==qf_put) zero=max(norm_k,zero)
                        else if (use_curve) then
                            zero=curve_boundary(side,0._dp,norm_k,early,segment_end,seg,nodes,rates,yields,cash)
                        else
                            zero=0
                            if (side==qf_put) then
                                zero=norm_k*exp(-base_r*segment_end)
                                if (early) zero=max(zero,norm_k)
                            end if
                        end if
                        do j=0,nv
                            call remap_cash_column(u(:,j),post,remap_i,remap_w,zero)
                            if (project) u(:,j)=max(u(:,j),payoff)
                        end do
                    else if (scheduled) then
                        zero = scheduled_boundary(side,0._dp,1._dp,segment_end,seg,nodes,rates,yields,cash,exercises,before)
                        if (decision .and. .not. pre_event .and. side==qf_put) zero=max(1._dp,zero)
                        do j=0,nv
                            call apply_cash_jump(side,equity,payoff,1._dp,cur_r,segment_end,cash_at,pre_event,u(:,j),post,zero)
                        end do
                    else if (use_curve) then
                        zero = curve_boundary(side,0._dp,1._dp,early,segment_end,seg,nodes,rates,yields,cash)
                        do j=0,nv
                            call apply_cash_jump(side,equity,payoff,1._dp,cur_r,segment_end,cash_at,early,u(:,j),post,zero)
                        end do
                    else
                        do j=0,nv
                            call apply_cash_jump(side,equity,payoff,1._dp,base_r,segment_end,cash_at,early,u(:,j),post)
                        end do
                    end if
                end if
                if (batch) panel(:,:,col)=u
            end do
            out%time_steps = out%time_steps+nsteps
            if (cash_at>0) evt=evt-1
            segment_start = segment_end
        end do

        cap_exp = 0
        if (use_curve .and. (early .or. scheduled)) then
            if (side == qf_call) then
                cap_exp = max_discount_exponent(maturity,base_q,active_yield,.true.)
            else
                cap_exp = max_discount_exponent(maturity,base_r,active_rate,.true.)
            end if
        end if
        if (batch) then
            do col=1,ncol
                cash_out(col)=out
                if (.not. good(col)) cycle
                call sample_grid(side,spot,cash_strikes(col),m,model%v0,x,v,panel(:,:,col),obstacles(:,col), &
                                 int_r,int_q,cap_exp,.false.,exercise_now,early,scheduled,use_curve,cash_out(col),strike)
            end do
            return
        end if
        if (present(grid)) then
            call move_alloc(x,grid%x)
            call move_alloc(v,grid%v)
            call move_alloc(u,grid%u)
            call move_alloc(payoff,grid%payoff)
            grid%int_r = int_r
            grid%int_q = int_q
            grid%cap_exponent = cap_exp
            grid%floor_european = nd == 0
            grid%exercise_now = exercise_now
            grid%early = early
            grid%scheduled = scheduled
            grid%use_curve = use_curve
            return
        end if
        call sample_grid(side,spot,strike,m,model%v0,x,v,u,payoff,int_r,int_q,cap_exp, &
                         nd==0,exercise_now,early,scheduled,use_curve,out)
    end subroutine jump_fd_price

    pure subroutine sample_grid(side,spot,strike,m,v0,x,v,u,payoff,int_r,int_q,cap_exp, &
                                floor_european,exercise_now,early,scheduled,use_curve,out,scale)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,m,v0,x(0:),v(0:),u(0:,0:),payoff(0:),int_r,int_q,cap_exp
        logical, intent(in) :: floor_european,exercise_now,early,scheduled,use_curve
        type(heston_fd_result), intent(inout) :: out
        real(dp), intent(in), optional :: scale
        real(dp) :: unit_value,norm_k
        real(dp) :: vp(0:2),p,lo,hi,slope(0:2),curvature(0:2),dx,ddx,dx_lo,dx_hi,tol
        integer :: ix,iv,j,jlo,jhi,jstart,jend
        logical :: any_exercise,all_exercise,active(3)

        unit_value=strike
        norm_k=1
        if (present(scale)) then
            unit_value=scale
            norm_k=strike/scale
        end if
        ix = min(max(1,count(x<=m)-1),ubound(x,1)-1)
        iv = min(max(1,count(v<=v0)-1),ubound(v,1)-1)
        ! Interpolate only the variance rows used at v0.
        jlo = iv-1
        jhi = iv+1
        if (v0 < v(1)) then
            jlo = 0
            jhi = 1
        end if
        do j=jlo,jhi
            vp(j-jlo) = interpolate3(x(ix-1:ix+1),u(ix-1:ix+1,j),m)
        end do
        if (jhi-jlo == 1) then
            p = vp(0)+(vp(1)-vp(0))*(v0/v(1))
        else
            p = interpolate3(v(jlo:jhi),vp,v0)
        end if
        lo = 0
        if (floor_european) lo = max(0._dp,real(side,dp)*(exp(m-int_q)-norm_k*exp(-int_r)))
        hi = merge(exp(m-int_q),norm_k*exp(-int_r),side==qf_call)
        if (early .or. exercise_now) lo = max(lo,real(side,dp)*(exp(m)-norm_k))
        if (early .or. scheduled) then
            if (use_curve) then
                hi = exp(merge(m,0._dp,side==qf_call)+cap_exp)
                if (side==qf_put) hi=norm_k*hi
            else
                hi = max(hi,merge(exp(m),norm_k,side==qf_call))
            end if
        end if
        if (.not. ieee_is_finite(p)) return
        if (p < lo-.003_dp*max(1._dp,hi) .or. p > hi+.003_dp*max(1._dp,hi)) return
        out%price = unit_value*min(hi,max(lo,p))
        out%status = qf_ok

        call sample_initial_vega(v0,v(jlo:jhi),vp(:jhi-jlo),unit_value,p,lo,hi, &
                                 u(ix-1:ix+1,jlo:jhi),payoff(ix-1:ix+1),early .or. exercise_now,out)

        ! Greeks use a quadratic centered at the nearest log-spot node for
        ! accuracy on this nonuniform grid, without changing the price
        ! interpolant or solving again. Hold v0 fixed.
        if (m-x(ix) > x(ix+1)-m) ix = min(ix+1,ubound(x,1)-1)
        jstart = jlo
        jend = jhi
        do j=jlo,jhi
            if (v0 == v(j)) then
                jstart = j
                jend = j
                exit
            end if
        end do
        any_exercise = .false.
        all_exercise = .false.
        if (early .or. exercise_now) then
            all_exercise = .true.
            do j=jstart,jend
                active = (payoff(ix-1:ix+1) > 0) .and. &
                    (abs(u(ix-1:ix+1,j)-payoff(ix-1:ix+1)) <= 64*epsilon(p)*max(1._dp,payoff(ix-1:ix+1)))
                any_exercise = any_exercise .or. any(active)
                all_exercise = all_exercise .and. all(active)
            end do
        end if
        if (all_exercise) then
            out%delta = real(side,dp)
            out%gamma = 0
            out%greeks_status = sv_greeks_ok
            return
        end if
        if (any_exercise) out%greeks_status = sv_greeks_exercise_boundary
        ! A material price clamp is not a differentiable grid interpolation.
        tol = 64*epsilon(p)*max(1._dp,abs(p))
        if (p < lo-tol .or. p > hi+tol) return
        do j=jlo,jhi
            dx_lo = (u(ix,j)-u(ix-1,j))/(x(ix)-x(ix-1))
            dx_hi = (u(ix+1,j)-u(ix,j))/(x(ix+1)-x(ix))
            curvature(j-jlo) = 2*(dx_hi-dx_lo)/(x(ix+1)-x(ix-1))
            slope(j-jlo) = dx_lo+curvature(j-jlo)*(m-.5_dp*(x(ix)+x(ix-1)))
        end do
        if (jhi-jlo == 1) then
            dx = slope(0)+(slope(1)-slope(0))*(v0/v(1))
            ddx = curvature(0)+(curvature(1)-curvature(0))*(v0/v(1))
        else
            dx = interpolate3(v(jlo:jhi),slope,v0)
            ddx = interpolate3(v(jlo:jhi),curvature,v0)
        end if
        out%delta = (unit_value/spot)*dx
        out%gamma = (unit_value/spot)*((ddx-dx)/spot)
        if (.not. any_exercise) out%greeks_status = sv_greeks_ok
    end subroutine sample_grid

    ! Differentiate the variance interpolant of the normalized price at
    ! fixed S, then chain through v0 = sigma0**2. Scale to one vol point.
    pure subroutine sample_initial_vega(v0,v,vp,scale,p,lo,hi,u,payoff,projected,out)
        real(dp), intent(in) :: v0,v(:),vp(:),scale,p,lo,hi,u(:,:),payoff(:)
        logical, intent(in) :: projected
        type(heston_fd_result), intent(inout) :: out
        real(dp) :: lower,upper,curvature,tol
        logical :: active(3)
        logical :: any_exercise,all_exercise
        integer :: j

        if (projected) then
            any_exercise=.false.
            all_exercise=.true.
            do j=1,size(v)
                active=(payoff>0) .and. (abs(u(:,j)-payoff)<=64*epsilon(p)*max(1._dp,payoff))
                any_exercise=any_exercise .or. any(active)
                all_exercise=all_exercise .and. all(active)
            end do
            if (all_exercise) then
                out%initial_vega=0
                out%initial_vega_status=sv_greeks_ok
                return
            end if
            if (any_exercise) then
                out%initial_vega_status=sv_greeks_exercise_boundary
                return
            end if
        end if
        ! Do not infer a vanishing volatility derivative merely from
        ! d(v0)/d(sigma0)=0 at a potentially singular variance boundary.
        if (v0<=0) return
        tol=64*epsilon(p)*max(1._dp,abs(p))
        if (p<lo-tol .or. p>hi+tol) return
        lower=(vp(2)-vp(1))/(v(2)-v(1))
        if (size(v)==3) then
            upper=(vp(3)-vp(2))/(v(3)-v(2))
            curvature=2*(upper-lower)/(v(3)-v(1))
            lower=lower+curvature*(v0-.5_dp*(v(1)+v(2)))
        end if
        out%initial_vega=(.02_dp*sqrt(v0)*scale)*lower
        out%initial_vega_status=sv_greeks_ok
    end subroutine sample_initial_vega

    ! Log-space cell average at the (possibly off-node) terminal kink.
    pure elemental function cell_payoff(side,left,right,kink,strike) result(value)
        integer, intent(in) :: side
        real(dp), intent(in) :: left,right,kink,strike
        real(dp) :: value,d
        if (side==qf_call) then
            d=right-max(left,kink)
            value=(exp(right)-exp(right-d)-strike*d)/(right-left)
        else
            d=min(right,kink)-left
            value=(strike*d-exp(left+d)+exp(left))/(right-left)
        end if
    end function cell_payoff

    pure subroutine cash_remap(stock,amount,idx,w)
        real(dp), intent(in) :: stock(0:),amount
        integer, intent(out) :: idx(0:)
        real(dp), intent(out) :: w(0:)
        real(dp) :: target
        integer :: i,j,n
        j=0
        n=ubound(stock,1)
        do i=0,n
            target=max(0._dp,stock(i)-amount)
            if (target<=stock(0)) then
                idx(i)=-1
                w(i)=target/stock(0)
            else
                do while (j<n-1)
                    if (stock(j+1)>=target) exit
                    j=j+1
                end do
                idx(i)=j
                w(i)=(target-stock(j))/(stock(j+1)-stock(j))
            end if
        end do
    end subroutine cash_remap

    pure subroutine remap_cash_column(column,old,idx,w,zero)
        real(dp), intent(inout) :: column(0:)
        real(dp), intent(out) :: old(0:)
        integer, intent(in) :: idx(0:)
        real(dp), intent(in) :: w(0:),zero
        integer :: i,j
        old=column
        do i=0,ubound(column,1)
            j=idx(i)
            if (j<0) then
                column(i)=(1-w(i))*zero+w(i)*old(0)
            else
                column(i)=(1-w(i))*old(j)+w(i)*old(j+1)
            end if
        end do
    end subroutine remap_cash_column

    ! Flatten a constant path before event merging so supplying equivalent
    ! flat rates does not alter the mesh or event stepping.
    pure subroutine prepare_carry(path,t,flat,active,base,ok)
        type(forward_path), intent(in), optional :: path
        real(dp), intent(in) :: t,flat
        type(forward_path), allocatable, intent(out) :: active
        real(dp), intent(out) :: base
        logical, intent(out) :: ok
        base = flat
        ok = .false.
        if (present(path)) then
            if (.not. valid_forward_path(path,t)) return
            if (size(path%rates) > 0) then
                if (maxval(abs(path%rates)) > .5_dp) return
                base = path%rates(1)
                if (any(path%rates /= base)) active = path
            end if
        end if
        ok = abs(base) <= .5_dp
    end subroutine prepare_carry

    pure subroutine fill_directions(x,v,r,q,p,compensate,w,ax,av,lev)
        real(dp), intent(in) :: x(0:),v(0:),r,q,compensate,w
        type(heston_parameters), intent(in) :: p
        real(dp), intent(out) :: ax(:,0:,0:),av(:,0:)
        real(dp), intent(in), optional :: lev(0:)
        integer :: i,j,nx,nv
        real(dp) :: mu,var
        nx=ubound(x,1)
        nv=ubound(v,1)
        ax=0
        av=0
        do j=0,nv
            var = w*v(j)
            mu = r-q-compensate-.5_dp*var
            do i=1,nx-1
                if (present(lev)) then
                    var=w*v(j)*lev(i)**2
                    mu=r-q-compensate-.5_dp*var
                end if
                call directional(x(i)-x(i-1),x(i+1)-x(i),mu,.5_dp*var,r,ax(:,i,j),centered=.true.)
            end do
        end do
        do j=1,nv-1
            call directional(v(j)-v(j-1),v(j+1)-v(j),w*(p%kappa*(p%theta-v(j))), &
                             w*(.5_dp*p%sigma**2*v(j)),r,av(:,j))
        end do
        ! Only the diffusion generator is time-changed. Discount and
        ! the compensated jump drift remain on calendar time.
        av(3,0) = w*(p%kappa*p%theta/v(1))
        av(2,0) = -av(3,0)-.5_dp*r
        av(1,nv) = w*(p%kappa*(v(nv)-p%theta)/(v(nv)-v(nv-1)))
        av(2,nv) = -av(1,nv)-.5_dp*r
    end subroutine fill_directions

    pure subroutine first_weights(l,r,w)
        real(dp), intent(in) :: l,r
        real(dp), intent(out) :: w(3)
        w(1) = -r/(l*(l+r))
        w(3) = l/(r*(l+r))
        w(2) = -w(1)-w(3)
    end subroutine first_weights

    pure subroutine directional(l,r,mu,diff,rate,a,centered)
        real(dp), intent(in) :: l,r,mu,diff,rate
        real(dp), intent(out) :: a(3)
        real(dp) :: w(3)
        logical, intent(in), optional :: centered
        logical :: use_upwind
        use_upwind = .true.
        if (present(centered)) use_upwind = .not. centered
        call first_weights(l,r,w)
        a(1) = 2*diff/(l*(l+r))+mu*w(1)
        a(3) = 2*diff/(r*(l+r))+mu*w(3)
        if (min(a(1),a(3)) < 0 .and. use_upwind) then
            ! One-sided drift only where centered drift would make an
            ! off-diagonal coefficient negative (low diffusion).
            a(1) = 2*diff/(l*(l+r))+max(-mu,0._dp)/l
            a(3) = 2*diff/(r*(l+r))+max(mu,0._dp)/r
        end if
        a(2) = -a(1)-a(3)-.5_dp*rate
    end subroutine directional

    pure subroutine factor(a,dt,c,ok)
        real(dp), intent(in) :: a(:,0:),dt
        real(dp), intent(out) :: c(:,0:)
        logical, intent(out) :: ok
        real(dp) :: pivot,z
        integer :: i
        z=0
        ok=.false.
        do i=0,ubound(a,2)
            pivot = 1-dt*a(2,i)+dt*a(1,i)*z
            if (pivot <= 64*epsilon(1._dp)) return
            c(1,i) = 1/pivot
            c(2,i) = -dt*a(3,i)*c(1,i)
            z = c(2,i)
        end do
        ok=.true.
    end subroutine factor

    pure subroutine apply_full(u,v,cross,wx,wv,ax,av,f,lev)
        real(dp), intent(in) :: u(0:,0:),v(0:),cross,wx(:,0:),wv(:,0:),ax(:,0:,0:),av(:,0:)
        real(dp), intent(out) :: f(0:,0:)
        real(dp), intent(in), optional :: lev(0:)
        real(dp) :: mixed
        integer :: i,j,s,t,nx,nv
        nx=ubound(u,1)
        nv=ubound(u,2)
        f=0
        do j=0,nv
            do i=1,nx-1
                f(i,j)=dot_product(ax(:,i,j),u(i-1:i+1,j))+av(2,j)*u(i,j)
                if (j>0) f(i,j)=f(i,j)+av(1,j)*u(i,j-1)
                if (j<nv) f(i,j)=f(i,j)+av(3,j)*u(i,j+1)
            end do
        end do
        if (cross == 0) return
        do j=1,nv-1
            do i=1,nx-1
                mixed=0
                do t=-1,1
                    do s=-1,1
                        mixed=mixed+wx(s+2,i)*wv(t+2,j)*u(i+s,j+t)
                    end do
                end do
                if (present(lev)) mixed=lev(i)*mixed
                f(i,j)=f(i,j)+cross*v(j)*mixed
            end do
        end do
    end subroutine apply_full

    pure subroutine sweep_x(y,base,a,c,dt,left,right)
        real(dp), intent(inout) :: y(0:,0:)
        real(dp), intent(in) :: base(0:,0:),a(:,0:,0:),c(:,0:,0:),dt,left,right
        real(dp) :: rhs
        integer :: i,j,nx
        nx=ubound(y,1)
        do j=0,ubound(y,2)
            y(0,j)=left
            y(nx,j)=right
            do i=1,nx-1
                rhs=y(i,j)-dt*dot_product(a(:,i,j),base(i-1:i+1,j))
                y(i,j)=c(1,i,j)*(rhs+dt*a(1,i,j)*y(i-1,j))
            end do
            do i=nx-1,1,-1
                y(i,j)=y(i,j)-c(2,i,j)*y(i+1,j)
            end do
        end do
    end subroutine sweep_x

    pure subroutine sweep_v(y,base,a,c,dt)
        real(dp), intent(inout) :: y(0:,0:)
        real(dp), intent(in) :: base(0:,0:),a(:,0:),c(:,0:),dt
        real(dp) :: rhs
        integer :: i,j,nv
        nv=ubound(y,2)
        do j=0,nv
            do i=1,ubound(y,1)-1
                rhs=y(i,j)-dt*a(2,j)*base(i,j)
                if (j<nv) rhs=rhs-dt*a(3,j)*base(i,j+1)
                if (j>0) rhs=rhs+dt*a(1,j)*(y(i,j-1)-base(i,j-1))
                y(i,j)=c(1,j)*rhs
            end do
        end do
        do j=nv-1,0,-1
            do i=1,ubound(y,1)-1
                y(i,j)=y(i,j)-c(2,j)*y(i,j+1)
            end do
        end do
    end subroutine sweep_v

    pure elemental function boundary(side,s,t,r,q,early) result(p)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,t,r,q
        logical, intent(in) :: early
        real(dp) :: p,u
        p=max(0._dp,real(side,dp)*(s*exp(-q*t)-exp(-r*t)))
        if (.not. early) return
        p=max(p,real(side,dp)*(s-1))
        if (r*q > 0 .and. abs(r-q)>1e-12_dp) then
            u=(log(abs(r))-log(abs(q))-log(s))/(r-q)
            if (u>0 .and. u<t) p=max(p,real(side,dp)*(s*exp(-q*u)-exp(-r*u)))
        end if
    end function boundary

    pure function interpolate3(x,u,z) result(y)
        real(dp), intent(in) :: x(3),u(3),z
        real(dp) :: y
        y=u(1)+(z-x(1))*((u(2)-u(1))/(x(2)-x(1))+(z-x(2))* &
          ((u(3)-u(2))/(x(3)-x(2))-(u(2)-u(1))/(x(2)-x(1)))/(x(3)-x(1)))
    end function interpolate3
end module qf_heston_fd
