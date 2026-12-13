! Three-factor operator and Hundsdorfer–Verwer sweeps adapted from QuantLib 1.44.
! See licenses/quantlib-heston-hull-white-fd.txt.
module qf_heston_hw_fd
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_cash, only: cash_dividends,cash_event_grid,merge_cash_decisions,make_cash_dividends
    use qf_dates, only: valid_day,actual_365_fixed
    use qf_discount, only: discount_curve,forward_path,discount_forward_path,curve_valuation_day,curve_valuation_mismatch
    use qf_fd_schedule, only: valid_forward_path
    use qf_exercise, only: exercise_schedule,exercise_event_grid,make_exercise_schedule
    implicit none
    private
    real(dp), parameter :: hv_theta=.5_dp+sqrt(3._dp)/6
    real(dp), parameter :: spot_bump=.01_dp
    type, public :: heston_hw_fd_result
        real(dp) :: price
        integer :: status
        integer :: spot_nodes=0, variance_nodes=0, rate_nodes=0, time_steps=0, exercise_steps=0, cash_events=0
        real(dp) :: delta=0._dp, gamma=0._dp, initial_vol_vega=0._dp
        integer :: greeks_status=qf_invalid
    end type
    public :: heston_hw_fd_price, heston_hw_fd_price_strip, remap_hw_cash_grid
    public :: heston_hw_fd_dated_price, heston_hw_fd_dated_strip
contains
    pure function heston_hw_fd_dated_price(side,spot,strike,expiry,rate_curve,yield_curve,model,hw,rho_sr, &
                                           spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise_days, &
                                           cash_days,cash_amounts,exercise_before_cash,expiry_before_cash,greeks) result(out)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: spot,strike,rho_sr
        type(discount_curve), intent(in) :: rate_curve,yield_curve
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        integer, intent(in), optional :: spot_nodes,variance_nodes,rate_nodes,time_steps,exercise_days(:),cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:)
        logical, intent(in), optional :: american,exercise_before_cash,expiry_before_cash,greeks
        type(heston_hw_fd_result) :: out,one(1)
        call heston_hw_fd_dated_strip(side,spot,[strike],expiry,rate_curve,yield_curve,model,hw,rho_sr,one, &
                                     spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise_days, &
                                     cash_days,cash_amounts,exercise_before_cash,expiry_before_cash,greeks)
        out=one(1)
    end function

    pure subroutine heston_hw_fd_dated_strip(side,spot,strike,expiry,rate_curve,yield_curve,model,hw,rho_sr,out, &
                                             spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise_days, &
                                             cash_days,cash_amounts,exercise_before_cash,expiry_before_cash,greeks)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: spot,strike(:),rho_sr
        type(discount_curve), intent(in) :: rate_curve,yield_curve
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        type(heston_hw_fd_result), intent(out) :: out(:)
        integer, intent(in), optional :: spot_nodes,variance_nodes,rate_nodes,time_steps,exercise_days(:),cash_days(:)
        real(dp), intent(in), optional :: cash_amounts(:)
        logical, intent(in), optional :: american,exercise_before_cash,expiry_before_cash,greeks
        type(forward_path) :: rp,qp
        type(exercise_schedule), allocatable :: exercise
        type(cash_dividends), allocatable :: dividends
        integer :: asof,status
        real(dp) :: t
        out=invalid_result()
        if (size(strike)/=size(out).or.size(out)==0) return
        asof=curve_valuation_day(rate_curve)
        if (asof/=curve_valuation_day(yield_curve)) then
            out%status=curve_valuation_mismatch
            return
        end if
        if (.not.(valid_day(asof).and.valid_day(expiry))) return
        call discount_forward_path(rate_curve,expiry,rp,status)
        if (status==qf_ok) call discount_forward_path(yield_curve,expiry,qp,status)
        if (status/=qf_ok) then
            out%status=status
            return
        end if
        t=actual_365_fixed(asof,expiry)
        if (present(exercise_days)) then
            if (.not.all(valid_day(exercise_days))) return
            if (any(exercise_days<asof).or.any(exercise_days>=expiry)) return
            if (size(exercise_days)>0) then
                allocate(exercise)
                call make_exercise_schedule(actual_365_fixed(asof,exercise_days),exercise,status)
                if (status/=qf_ok) return
            end if
        end if
        if (present(cash_days).neqv.present(cash_amounts)) return
        if (present(cash_days)) then
            if (.not.all(valid_day(cash_days))) return
            if (any(cash_days<=asof).or.any(cash_days>expiry)) return
            allocate(dividends)
            call make_cash_dividends(actual_365_fixed(asof,cash_days),cash_amounts,dividends,status)
            if (status/=qf_ok) return
        end if
        call heston_hw_fd_price_strip(side,spot,strike,t,0._dp,0._dp,model,hw,rho_sr,out, &
                                     spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise, &
                                     dividends,exercise_before_cash,expiry_before_cash,rp,qp,greeks)
    end subroutine

    pure logical function supported_path(path,t)
        type(forward_path), intent(in), optional :: path
        real(dp), intent(in) :: t
        supported_path=.true.
        if (.not.present(path)) return
        supported_path=.false.
        if (.not.valid_forward_path(path,t)) return
        if (size(path%rates)>4096.or.any(abs(path%rates)>.5_dp)) return
        supported_path=.true.
    end function

    pure real(dp) function instantaneous(path,flat,t) result(f)
        type(forward_path), intent(in), optional :: path
        real(dp), intent(in) :: flat,t
        integer :: l,h,i
        f=flat
        if (.not.present(path)) return
        if (size(path%ends)==0) return
        l=1; h=size(path%ends)
        do while (l<h)
            i=(l+h)/2
            if (path%ends(i)>t) then
                h=i
            else
                l=i+1
            end if
        end do
        f=path%rates(l)
    end function

    ! All inputs are strictly sorted. An ex/decision node is kept exactly
    ! if it coincides with a curve knot. Curves carry no cash or decision.
    pure subroutine merge_carry_knots(events,jumps,decisions,rp,qp)
        real(dp), allocatable, intent(inout) :: events(:),jumps(:)
        integer, allocatable, intent(inout) :: decisions(:)
        type(forward_path), intent(in), optional :: rp,qp
        real(dp), allocatable :: t(:),d(:)
        integer, allocatable :: a(:)
        real(dp) :: r,q,e,x
        integer :: i,ri,qi,n,nr,nq,cap
        nr=0; nq=0
        if (present(rp)) nr=max(0,size(rp%ends)-1)
        if (present(qp)) nq=max(0,size(qp%ends)-1)
        if (nr+nq==0) return
        cap=size(events)+nr+nq
        allocate(t(cap),d(cap),a(cap))
        i=1; ri=1; qi=1; n=0
        do while (i<=size(events))
            e=events(i); r=huge(e); q=huge(e)
            if (ri<=nr) r=rp%ends(ri)
            if (qi<=nq) q=qp%ends(qi)
            x=min(e,r,q)
            n=n+1
            t(n)=x; d(n)=0; a(n)=0
            if (x==e) then
                d(n)=jumps(i); a(n)=decisions(i)
                i=i+1
            end if
            if (x==r) ri=ri+1
            if (x==q) qi=qi+1
        end do
        events=t(:n); jumps=d(:n); decisions=a(:n)
    end subroutine

    pure elemental function heston_hw_fd_price(side,spot,strike,maturity,rate,yield,model,hw,rho_sr, &
                                              spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise, &
                                              dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path, &
                                              greeks) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,yield,rho_sr
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        integer, intent(in), optional :: spot_nodes,variance_nodes,rate_nodes,time_steps
        logical, intent(in), optional :: american
        type(exercise_schedule), intent(in), optional :: exercise
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash,expiry_before_cash,greeks
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(heston_hw_fd_result) :: out,result(1)
        call heston_hw_fd_price_strip(side,spot,[strike],maturity,rate,yield,model,hw,rho_sr,result, &
                                     spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise, &
                                     dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path,greeks)
        out=result(1)
    end function

    pure subroutine heston_hw_fd_price_strip(side,spot,strike,maturity,rate,yield,model,hw,rho_sr,out, &
                                             spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise, &
                                             dividends,exercise_before_cash,expiry_before_cash,rate_path,yield_path,greeks)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike(:),maturity,rate,yield,rho_sr
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        type(heston_hw_fd_result), intent(out) :: out(:)
        integer, intent(in), optional :: spot_nodes,variance_nodes,rate_nodes,time_steps
        logical, intent(in), optional :: american,exercise_before_cash,expiry_before_cash,greeks
        type(exercise_schedule), intent(in), optional :: exercise
        type(cash_dividends), intent(in), optional :: dividends
        type(forward_path), intent(in), optional :: rate_path,yield_path
        real(dp), allocatable :: cash_t(:),cash_amount(:),tau(:)
        logical :: before,expiry_before,want_greeks
        integer :: i,n,status
        out=invalid_result()
        if (size(out)/=size(strike).or.size(strike)==0) return
        if (.not.ieee_is_finite(maturity)) return
        if (maturity<0.or.maturity>30) return
        if (.not.(supported_path(rate_path,maturity).and.supported_path(yield_path,maturity))) return
        before=.false.
        expiry_before=.false.
        if (present(exercise_before_cash)) before=exercise_before_cash
        if (present(expiry_before_cash)) expiry_before=expiry_before_cash
        call cash_event_grid(dividends,maturity,1._dp,tau,cash_amount,status,cash_t,allow_at_maturity=.true.)
        if (status/=qf_ok) return
        want_greeks=.false.
        if (present(greeks)) want_greeks=greeks
        n=size(cash_t)
        if (n>0.and.expiry_before) then
            if (cash_t(n)==maturity) n=n-1
        end if
        if (n==0) then
            call solve_strip(side,spot,strike,maturity,rate,yield,model,hw,rho_sr,out, &
                             spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise,cash_t(:0),cash_amount(:0), &
                             before,rate_path,yield_path,want_greeks)
        else
            ! Fixed dollar dividends break spot/strike homogeneity.
            do i=1,size(strike)
                if (.not.ieee_is_finite(strike(i))) cycle
                if (strike(i)<1.e-20_dp.or.strike(i)>1.e20_dp) cycle
                call solve_strip(side,spot,strike(i:i),maturity,rate,yield,model,hw,rho_sr,out(i:i), &
                             spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise,cash_t(:n), &
                             cash_amount(:n)/strike(i),before,rate_path,yield_path,want_greeks)
            end do
        end if
    end subroutine

    pure subroutine solve_strip(side,spot,strike,maturity,rate,yield,model,hw,rho_sr,out, &
                                spot_nodes,variance_nodes,rate_nodes,time_steps,american,exercise,cash_times,cash,before, &
                                rate_path,yield_path,want_greeks)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike(:),maturity,rate,yield,rho_sr
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        type(heston_hw_fd_result), intent(out) :: out(:)
        integer, intent(in), optional :: spot_nodes,variance_nodes,rate_nodes,time_steps
        logical, intent(in), optional :: american
        type(exercise_schedule), intent(in), optional :: exercise
        real(dp), intent(in) :: cash_times(:),cash(:)
        logical, intent(in) :: before,want_greeks
        type(forward_path), intent(in), optional :: rate_path,yield_path
        real(dp), allocatable :: x(:),v(:),r(:),u(:,:,:),surface(:),tau(:),events(:),payoff(:)
        real(dp), allocatable :: vega_surface(:)
        real(dp), allocatable :: mesh_times(:),jumps(:),stock(:),zero(:),terminal(:)
        integer, allocatable :: decisions(:)
        real(dp) :: max_x,sigv,sigr,decay,bt,scale,delta,ta,tb,t,vol,vmax,nan,f,px,l,h,final_cash,d
        real(dp) :: carry,carry_max,disc,disc_max,funding,yield_f,ratio,raw,down,up,bump,down_ratio,up_ratio
        integer :: nx,nv,nr,nt,i,j,k,e,sub,nstep,exsteps,status,mid,n,applied
        logical :: am,scheduled,usable,ok,track_zero,at_cash,exercise_now
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=invalid_result()
        if (size(out)/=size(strike).or.size(out)==0) return
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([spot,maturity,rate,yield,rho_sr,model%v0,model%kappa,model%theta, &
                                 model%sigma,model%rho,hw%mean_reversion,hw%rate_vol]))) return
        if (spot<1.e-20_dp.or.spot>1.e20_dp.or.maturity<0.or.maturity>30.or.max(abs(rate),abs(yield))>.5_dp) return
        if (min(model%v0,model%kappa,model%theta,model%sigma,hw%mean_reversion,hw%rate_vol)<0) return
        if (max(model%v0,model%theta)>4.or.max(model%kappa,hw%mean_reversion)>30.or. &
            model%sigma>5.or.hw%rate_vol>.25_dp) return
        if (abs(model%rho)>1.or.abs(rho_sr)>1) return
        if (model%rho**2+rho_sr**2>1+8*epsilon(1._dp)) return
        nx=129; nv=37; nr=25; nt=100
        if (present(spot_nodes)) nx=spot_nodes
        if (present(variance_nodes)) nv=variance_nodes
        if (present(rate_nodes)) nr=rate_nodes
        if (present(time_steps)) nt=time_steps
        if (nx<17.or.nx>513.or.nv<5.or.nv>129.or.nr<5.or.nr>101.or.nt<1.or.nt>4096) return
        if (mod(nx,2)==0.or.mod(nr,2)==0) return
        am=.false.
        if (present(american)) am=american
        if (am.and.present(exercise)) return
        if (maturity==0) then
            do i=1,size(strike)
                if (.not.ieee_is_finite(strike(i))) cycle
                if (strike(i)<=0) cycle
                out(i)%price=max(side*(spot-strike(i)),0._dp)
                out(i)%status=qf_expired
                if (.not.want_greeks) cycle
                out(i)%initial_vol_vega=0
                out(i)%greeks_status=qf_expired
                if (spot==strike(i)) cycle ! Payoff kink: spot derivatives undefined.
                out(i)%delta=merge(real(side,dp),0._dp,side*(spot-strike(i))>0)
                out(i)%gamma=0
            end do
            return
        end if
        if (present(exercise)) then
            call exercise_event_grid(exercise,maturity,tau,status,events)
            if (status/=qf_ok) return
        else
            allocate(events(0))
        end if
        n=size(cash_times)
        final_cash=0
        if (n>0) then
            if (cash_times(n)==maturity) then
                final_cash=cash(n)
                n=n-1
            end if
        end if
        ! Existing helper requires a maturity sentinel; it merges near-coincident
        ! interior decisions with the cash timestamp, without losing either.
        events=[events,maturity]
        call merge_cash_decisions(events,cash_times(:n),cash(:n),mesh_times,jumps,decisions)
        call merge_carry_knots(mesh_times,jumps,decisions,rate_path,yield_path)
        if (int(nx,int64)*nv*nr*(nt+size(mesh_times))>350000000_int64) return
        usable=.false.
        do i=1,size(strike)
            if (.not.ieee_is_finite(strike(i))) cycle
            if (strike(i)>=1.e-20_dp.and.strike(i)<=1.e20_dp) then
                usable=.true.
                out(i)%status=qf_no_convergence
            end if
        end do
        if (.not.usable) return
        allocate(x(nx),v(nv),r(nr),u(nx,nv,nr),surface(nx),payoff(nx))
        decay=exp(-model%kappa*maturity)
        bt=mean_kernel(model%kappa,maturity)
        sigv=model%sigma*sqrt(model%v0*decay*bt+.5_dp*model%theta*model%kappa*bt**2)
        vmax=max(.008_dp, max(model%v0,model%theta)+8*sigv,1.25_dp*model%v0)
        sigr=hw%rate_vol*sqrt(mean_kernel(2*hw%mean_reversion,maturity))
        vol=sqrt(max(model%v0,model%theta)*maturity)
        carry=0
        carry_max=0
        disc=0
        disc_max=0
        ta=0
        do e=1,size(mesh_times)
            tb=mesh_times(e)
            t=.5_dp*(ta+tb)
            funding=instantaneous(rate_path,rate,t)
            yield_f=instantaneous(yield_path,yield,t)
            carry=carry+(funding-yield_f)*(tb-ta)
            carry_max=max(carry_max,abs(carry))
            disc=disc+funding*(tb-ta)
            disc_max=max(disc_max,abs(disc))
            ta=tb
        end do
        if (.not.present(rate_path).and..not.present(yield_path)) then
            carry_max=abs(rate-yield)*maturity
            disc_max=abs(rate)*maturity
        end if
        max_x=max(.8_dp,6*vol+6*sigr*maturity+carry_max)
        if (max_x>25.or.vmax>50) return
        do i=1,nx
            f=2*real(i-1,dp)/(nx-1)-1
            x(i)=max_x*sinh(2.5_dp*f)/sinh(2.5_dp)
        end do
        stock=exp(x)
        do j=1,nv
            v(j)=vmax*(real(j-1,dp)/(nv-1))**2
        end do
        scale=max(1.e-6_dp,7*sigr)
        mid=(nr+1)/2
        do k=1,nr
            r(k)=scale*real(k-mid,dp)/(mid-1)
        end do
        do i=1,nx
            payoff(i)=max(side*(exp(x(i))-1),0._dp)
        end do
        terminal=payoff
        if (final_cash==0) then
            ! Same terminal smoothing as the original no-cash grid.
            i=(nx+1)/2
            l=.5_dp*x(i-1)
            h=.5_dp*x(i+1)
            terminal(i)=.5_dp*(mean_payoff(qf_call,l,h)+mean_payoff(qf_put,l,h))
        else
            terminal=max(side*(max(stock-final_cash,0._dp)-1),0._dp)
            do i=2,nx-1
                l=.5_dp*(x(i-1)+x(i))
                h=.5_dp*(x(i)+x(i+1))
                if (1+final_cash>=exp(l).and.1+final_cash<=exp(h)) then
                    if (side==qf_call) then
                        terminal(i)=avg_call(l,h,1+final_cash)
                    else
                        terminal(i)=1+avg_call(l,h,1+final_cash)-avg_call(l,h,final_cash)
                    end if
                end if
                if (side==qf_put.and.final_cash>=exp(l).and.final_cash<=exp(h)) then
                    ! Average both knees exactly if the same cell contains both.
                    terminal(i)=1+avg_call(l,h,1+final_cash)-avg_call(l,h,final_cash)
                end if
            end do
        end if
        do k=1,nr
            do j=1,nv
                u(:,j,k)=terminal
            end do
        end do
        allocate(zero(nr))
        zero=merge(1._dp,0._dp,side==qf_put)
        track_zero=side==qf_put.and.n>0
        nstep=0
        exsteps=0
        applied=merge(1,0,final_cash>0)
        tb=maturity
        do e=size(mesh_times)-1,0,-1
            ta=0
            d=0
            if (e>0) then
                ta=mesh_times(e)
                d=jumps(e)
            end if
            sub=0
            if (tb>ta) sub=ceiling((tb-ta)/(maturity/nt)-16*epsilon(1._dp))
            if (tb>ta) sub=max(1,sub)
            if (sub>0) then
                delta=(tb-ta)/sub
                funding=instantaneous(rate_path,rate,.5_dp*(tb+ta))
                yield_f=instantaneous(yield_path,yield,.5_dp*(tb+ta))
            end if
            do i=1,sub
                t=tb-(i-.5_dp)*delta
                if (track_zero) then
                    call hv_step(u,x,v,r,t,delta,funding,yield_f,model,hw,rho_sr,ok,zero)
                else
                    call hv_step(u,x,v,r,t,delta,funding,yield_f,model,hw,rho_sr,ok)
                end if
                if (.not.ok) return
                nstep=nstep+1
                if (.not.all(ieee_is_finite(u))) return
                if (maxval(abs(u))>100*exp(max_x+disc_max)) return
                scheduled=.false.
                if (e>0.and.i==sub) scheduled=decisions(e)>0
                at_cash=d>0.and.i==sub
                if ((am.or.scheduled).and.(.not.at_cash.or..not.before)) then
                    call project(u,payoff)
                    if (track_zero) zero=max(zero,1._dp)
                    exsteps=exsteps+1
                end if
                if (at_cash) then
                    call remap_hw_cash_grid(stock,d,zero,u,status)
                    if (status/=qf_ok) return
                    applied=applied+1
                    if ((am.or.scheduled).and.before) then
                        call project(u,payoff)
                        if (track_zero) zero=max(zero,1._dp)
                        exsteps=exsteps+1
                    end if
                end if
            end do
            if (sub==0.and.e>0) then
                if (decisions(e)>0) then
                    call project(u,payoff)
                    exsteps=exsteps+1
                end if
            end if
            tb=ta
        end do
        exercise_now=am
        if (size(events)>0) exercise_now=exercise_now.or.events(1)==0
        if (want_greeks) then
            allocate(vega_surface(nx))
            do i=1,nx
                ! On this fixed mesh, v0 determines where we sample the solution.
                ! Differentiate in v, then apply dv/d(sqrt(v)) = 2*sqrt(v).
                vega_surface(i)=2*sqrt(model%v0)*quadratic(v,u(i,:,mid),model%v0,slope=.true.)
            end do
        end if
        do i=1,nx
            surface(i)=quadratic(v,u(i,:,mid),model%v0)
        end do
        do i=1,size(strike)
            if (.not.ieee_is_finite(strike(i))) cycle
            if (strike(i)<1.e-20_dp.or.strike(i)>1.e20_dp) cycle
            out(i)=heston_hw_fd_result(nan,qf_no_convergence,nx,nv,nr,nstep,exsteps,applied,nan,nan,nan)
            ratio=spot/strike(i)
            f=log(ratio)
            ! No extrapolation or interpolation on the outer boundary cell.
            if (f<x(2).or.f>x(nx-1)) cycle
            raw=quadratic(stock,surface,ratio)
            if (raw< -1.e-8_dp) cycle
            px=price_floor(raw,ratio,side,exercise_now)
            out(i)%price=px*strike(i)
            out(i)%status=qf_ok
            if (.not.want_greeks) cycle
            out(i)%greeks_status=qf_no_convergence
            bump=spot_bump*ratio
            down_ratio=ratio-bump
            up_ratio=ratio+bump
            if (down_ratio<stock(2).or.up_ratio>stock(nx-1)) cycle
            down=price_floor(quadratic(stock,surface,down_ratio),down_ratio,side,exercise_now)
            up=price_floor(quadratic(stock,surface,up_ratio),up_ratio,side,exercise_now)
            out(i)%delta=(up-down)/(2*bump)
            out(i)%gamma=((up-px)-(px-down))/(bump*bump*strike(i))
            out(i)%initial_vol_vega=0
            if (raw>=0.and.raw>=px) then
                out(i)%initial_vol_vega=quadratic(stock,vega_surface,ratio)*strike(i)
            end if
            out(i)%greeks_status=qf_ok
        end do
    end subroutine

    pure elemental real(dp) function price_floor(p,s,side,exercise_now) result(value)
        real(dp), intent(in) :: p,s
        integer, intent(in) :: side
        logical, intent(in) :: exercise_now
        value=max(p,0._dp)
        if (exercise_now) value=max(value,side*(s-1))
    end function

    pure function invalid_result() result(out)
        type(heston_hw_fd_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_hw_fd_result(price=nan,status=qf_invalid,delta=nan,gamma=nan,initial_vol_vega=nan)
    end function

    ! Each (variance, short-rate) line is a distinct continuation function.
    ! Positive spot grid; the missing absorbing-zero node is supplied per rate.
    pure subroutine remap_hw_cash_grid(s,amount,zero,u,status)
        real(dp), intent(in) :: s(:),amount,zero(:)
        real(dp), intent(inout) :: u(:,:,:)
        integer, intent(out) :: status
        real(dp) :: old(size(s)),weight(size(s)),target
        integer :: lo(size(s)),i,j,k,n,p
        n=size(s)
        status=qf_invalid
        if (n<2.or.size(u,1)/=n.or.size(u,3)/=size(zero)) return
        if (.not.all(ieee_is_finite(s)).or..not.ieee_is_finite(amount)) return
        if (s(1)<=0.or.any(s(2:)<=s(:n-1)).or.amount<0) return
        status=qf_ok
        if (amount==0) return
        p=1
        do i=1,n
            target=max(s(i)-amount,0._dp)
            if (target<=s(1)) then
                lo(i)=0
                weight(i)=target/s(1)
            else
                do while (p<n-1)
                    if (s(p+1)>=target) exit
                    p=p+1
                end do
                lo(i)=p
                weight(i)=(target-s(p))/(s(p+1)-s(p))
            end if
        end do
        do k=1,size(u,3)
            do j=1,size(u,2)
                old=u(:,j,k)
                do i=1,n
                    p=lo(i)
                    if (p==0) then
                        u(i,j,k)=zero(k)+weight(i)*(old(1)-zero(k))
                    else
                        u(i,j,k)=old(p)+weight(i)*(old(p+1)-old(p))
                    end if
                end do
            end do
        end do
    end subroutine

    pure elemental real(dp) function avg_call(loglo,loghi,k) result(p)
        ! Analytic mean of (S-K)+ on a log-spot cell.
        real(dp), intent(in) :: loglo,loghi,k
        real(dp) :: a
        a=max(loglo,log(k))
        p=0
        if (loghi>a) p=(exp(loghi)-exp(a)-k*(loghi-a))/(loghi-loglo)
    end function

    pure elemental real(dp) function mean_kernel(a,t) result(b)
        real(dp), intent(in) :: a,t
        real(dp) :: z
        z=a*t
        if (abs(z)<1.e-3_dp) then
            b=t*(1-z*(.5_dp-z*(1._dp/6-z*(1._dp/24-z/120))))
        else
            b=(1-exp(-z))/a
        end if
    end function

    pure elemental real(dp) function mean_payoff(side,l,h) result(p)
        integer,intent(in) :: side
        real(dp),intent(in) :: l,h
        real(dp) :: a,b
        p=0
        if (side==qf_call) then
            a=max(l,0._dp)
            if (h>a) p=(exp(h)-exp(a)-(h-a))/(h-l)
        else
            b=min(h,0._dp)
            if (b>l) p=(b-l-exp(b)+exp(l))/(h-l)
        end if
    end function

    pure subroutine project(u,payoff)
        real(dp), intent(inout) :: u(:,:,:)
        real(dp), intent(in) :: payoff(:)
        integer :: j,k
        do k=1,size(u,3)
            do j=1,size(u,2)
                u(:,j,k)=max(u(:,j,k),payoff)
            end do
        end do
    end subroutine

    pure real(dp) function quadratic(x,y,a,slope) result(value)
        real(dp), intent(in) :: x(:),y(:),a
        logical, intent(in), optional :: slope
        integer :: j,n,i
        real(dp) :: first,second,curve
        n=size(x)
        do j=2,n-1
            if (x(j)>a) exit
        end do
        i=max(1,min(n-2,j-1))
        first=(y(i+1)-y(i))/(x(i+1)-x(i))
        second=(y(i+2)-y(i+1))/(x(i+2)-x(i+1))
        curve=(second-first)/(x(i+2)-x(i))
        value=y(i)+(a-x(i))*(first+(a-x(i+1))*curve)
        if (present(slope)) then
            if (slope) value=first+((a-x(i))+(a-x(i+1)))*curve
        end if
    end function

    pure subroutine derivatives(x,d,d2)
        real(dp), intent(in) :: x(:)
        real(dp), intent(out) :: d(:,:),d2(:,:)
        real(dp) :: l,r
        integer :: i,n
        n=size(x)
        d2=0
        d(:,1)=[0._dp,-1._dp,1._dp]/(x(2)-x(1))
        d(:,n)=[-1._dp,1._dp,0._dp]/(x(n)-x(n-1))
        do i=2,n-1
            l=x(i)-x(i-1); r=x(i+1)-x(i)
            d(:,i)=[-r/l,r/l-l/r,l/r]/(l+r)
            d2(:,i)=2*[1/l,-(1/l+1/r),1/r]/(l+r)
        end do
    end subroutine

    pure function row(d,d2,x,i,mu,diff,discount) result(c)
        real(dp), intent(in) :: d(3),d2(3),x(:),mu,diff,discount
        integer, intent(in) :: i
        real(dp) :: c(3),w
        c=mu*d+diff*d2
        if (i>1.and.i<size(x).and.min(c(1),c(3))<0) then
            ! Monotone direction at drift-dominated cells (notably variance zero).
            c=diff*d2
            if (mu>=0) then
                w=mu/(x(i+1)-x(i))
                c(2:3)=c(2:3)+[-w,w]
            else
                w=mu/(x(i)-x(i-1))
                c(1:2)=c(1:2)+[-w,w]
            end if
        end if
        c(2)=c(2)-discount
    end function

    pure subroutine hv_step(u,x,v,r,t,dt,rate,yield,m,hw,rho_sr,ok,zero)
        real(dp), intent(inout) :: u(:,:,:)
        real(dp), intent(in) :: x(:),v(:),r(:),t,dt,rate,yield,rho_sr
        type(heston_parameters), intent(in) :: m
        type(heston_hw_rate_parameters), intent(in) :: hw
        logical, intent(out) :: ok
        real(dp), intent(inout), optional :: zero(:)
        real(dp) :: zp(size(r))
        real(dp) :: lx(3,size(x),size(v),size(r)),lv(3,size(v)),lr(3,size(r))
        real(dp) :: fx(3,size(x),size(v),size(r)),fv(3,size(v)),fr(3,size(r))
        real(dp) :: dx(3,size(x)),dv(3,size(v)),dr(3,size(r))
        real(dp) :: dxx(3,size(x)),dvv(3,size(v)),drr(3,size(r))
        real(dp) :: base(size(x),size(v),size(r)), y(size(x),size(v),size(r)), z(size(x),size(v),size(r))
        real(dp) :: q(size(x),size(v),size(r)), diff(size(x),size(v),size(r))
        real(dp) :: shift,short,mu,ad,w,s(size(x)),ds(3,size(x))
        integer :: i,j,k,a
        ok=.false.
        s=exp(x)
        call derivatives(s,ds,dxx)
        do i=1,size(x)
            dx(:,i)=s(i)*ds(:,i)
        end do
        call derivatives(v,dv,dvv)
        call derivatives(r,dr,drr)
        shift=rate+.5_dp*(hw%rate_vol*mean_kernel(hw%mean_reversion,t))**2
        ad=hv_theta*dt
        do j=1,size(v)
            lv(:,j)=row(dv(:,j),dvv(:,j),v,j,m%kappa*(m%theta-v(j)),.5_dp*m%sigma**2*v(j),0._dp)
        end do
        do k=1,size(r)
            short=r(k)+shift
            lr(:,k)=row(dr(:,k),drr(:,k),r,k,-hw%mean_reversion*r(k),.5_dp*hw%rate_vol**2,short)
            do j=1,size(v)
                do i=2,size(x)-1
                    mu=(short-yield)*s(i)
                    lx(:,i,j,k)=row(ds(:,i),dxx(:,i),s,i,mu,.5_dp*v(j)*s(i)**2,0._dp)
                end do
                ! The far-stock asymptote is affine in S, not in log(S).
                w=(short-yield)/(exp(x(2)-x(1))-1)
                lx(:,1,j,k)=[0._dp,-w,w]
                i=size(x)
                w=(short-yield)/(1-exp(x(i-1)-x(i)))
                lx(:,i,j,k)=[-w,w,0._dp]
            end do
        end do
        call factor(lv,ad,fv,ok)
        if (.not.ok) return
        call factor(lr,ad,fr,ok)
        if (.not.ok) return
        do k=1,size(r)
            do j=1,size(v)
                call factor(lx(:,:,j,k),ad,fx(:,:,j,k),ok)
                if (.not.ok) return
            end do
        end do
        call total(u,q)
        base=u+dt*q
        y=base
        do a=1,3
            call direction(a,u,q)
            y=y-ad*q
            call sweep(a,y)
        end do
        diff=y-u
        call total(diff,q)
        z=base+.5_dp*dt*q
        do a=1,3
            call direction(a,y,q)
            z=z-ad*q
            call sweep(a,z)
        end do
        u=z
        if (present(zero)) then
            ! Absorbing zero is a rate-only claim. Advance it with CN using
            ! the same short-rate drift and discount as the full grid.
            call factor(lr,.5_dp*dt,fr,ok)
            if (.not.ok) return
            call apply(lr,zero,zp)
            zero=zero+.5_dp*dt*zp
            call solve(fr,zero)
        end if
    contains
        pure subroutine direction(a,b,c)
            integer,intent(in) :: a
            real(dp),intent(in) :: b(:,:,:)
            real(dp),intent(out) :: c(:,:,:)
            integer :: i,j,k
            select case(a)
            case(1)
                do k=1,size(r)
                    do j=1,size(v)
                        call apply(lx(:,:,j,k),b(:,j,k),c(:,j,k))
                    end do
                end do
            case(2)
                c=0
                do j=1,size(v)
                    c(:,j,:)=lv(2,j)*b(:,j,:)
                    if (j>1) c(:,j,:)=c(:,j,:)+lv(1,j)*b(:,j-1,:)
                    if (j<size(v)) c(:,j,:)=c(:,j,:)+lv(3,j)*b(:,j+1,:)
                end do
            case(3)
                c=0
                do k=1,size(r)
                    c(:,:,k)=lr(2,k)*b(:,:,k)
                    if (k>1) c(:,:,k)=c(:,:,k)+lr(1,k)*b(:,:,k-1)
                    if (k<size(r)) c(:,:,k)=c(:,:,k)+lr(3,k)*b(:,:,k+1)
                end do
            end select
        end subroutine
        pure subroutine sweep(a,b)
            integer,intent(in) :: a
            real(dp),intent(inout) :: b(:,:,:)
            integer :: i,j,k
            select case(a)
            case(1)
                do k=1,size(r)
                    do j=1,size(v)
                        call solve(fx(:,:,j,k),b(:,j,k))
                    end do
                end do
            case(2)
                do j=1,size(v)
                    if (j>1) b(:,j,:)=b(:,j,:)-fv(1,j)*b(:,j-1,:)
                    b(:,j,:)=b(:,j,:)*fv(2,j)
                end do
                do j=size(v)-1,1,-1
                    b(:,j,:)=b(:,j,:)-fv(3,j)*b(:,j+1,:)
                end do
            case(3)
                do k=1,size(r)
                    if (k>1) b(:,:,k)=b(:,:,k)-fr(1,k)*b(:,:,k-1)
                    b(:,:,k)=b(:,:,k)*fr(2,k)
                end do
                do k=size(r)-1,1,-1
                    b(:,:,k)=b(:,:,k)-fr(3,k)*b(:,:,k+1)
                end do
            end select
        end subroutine
        pure subroutine total(b,c)
            real(dp),intent(in) :: b(:,:,:)
            real(dp),intent(out) :: c(:,:,:)
            real(dp) :: tmp(size(x),size(v),size(r)), bx(size(x),size(v),size(r))
            real(dp) :: cv,cr
            integer :: i,j,k,l
            call direction(1,b,c)
            call direction(2,b,tmp)
            c=c+tmp
            call direction(3,b,tmp)
            c=c+tmp
            do k=1,size(r)
                do j=1,size(v)
                    call apply(dx,b(:,j,k),bx(:,j,k))
                end do
            end do
            do k=1,size(r)
                do j=1,size(v)
                    cv=m%rho*m%sigma*v(j)
                    cr=rho_sr*hw%rate_vol*sqrt(v(j))
                    do l=-1,1
                        if (j+l>=1.and.j+l<=size(v)) &
                            c(2:size(x)-1,j,k)=c(2:size(x)-1,j,k)+cv*dv(l+2,j)*bx(2:size(x)-1,j+l,k)
                        if (k+l>=1.and.k+l<=size(r)) &
                            c(2:size(x)-1,j,k)=c(2:size(x)-1,j,k)+cr*dr(l+2,k)*bx(2:size(x)-1,j,k+l)
                    end do
                end do
            end do
        end subroutine
    end subroutine

    pure subroutine apply(l,u,res)
        real(dp), intent(in) :: l(:,:),u(:)
        real(dp), intent(out) :: res(:)
        integer :: i,n
        n=size(u)
        res(1)=l(2,1)*u(1)+l(3,1)*u(2)
        do i=2,n-1
            res(i)=l(1,i)*u(i-1)+l(2,i)*u(i)+l(3,i)*u(i+1)
        end do
        res(n)=l(1,n)*u(n-1)+l(2,n)*u(n)
    end subroutine

    pure subroutine factor(l,dt,f,ok)
        real(dp), intent(in) :: l(:,:),dt
        real(dp), intent(out) :: f(:,:)
        logical, intent(out) :: ok
        real(dp) :: d
        integer :: i
        ok=.false.
        do i=1,size(l,2)
            f(1,i)=-dt*l(1,i)
            d=1-dt*l(2,i)
            if (i>1) d=d-f(1,i)*f(3,i-1)
            if (d<=.01_dp) return
            f(2,i)=1/d
            f(3,i)=-dt*l(3,i)*f(2,i)
        end do
        ok=.true.
    end subroutine

    pure subroutine solve(f,b)
        real(dp), intent(in) :: f(:,:)
        real(dp), intent(inout) :: b(:)
        integer :: i,n
        n=size(b)
        b(1)=b(1)*f(2,1)
        do i=2,n
            b(i)=(b(i)-f(1,i)*b(i-1))*f(2,i)
        end do
        do i=n-1,1,-1
            b(i)=b(i)-f(3,i)*b(i+1)
        end do
    end subroutine
end module
