! CIR equity operator splitting adapted from QuantLib 1.41 fdmcirop.cpp.
! Copyright (C) 2020 Lew Wei Hao. See licenses/quantlib-cir-vanilla.txt.
! The generator here uses the Ito coefficients of the stated CIR process.
! HV stages follow qf_heston_fd; see licenses/quantlib-heston-fd.txt.
module qf_cir_equity
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_expired,qf_invalid,qf_no_convergence,bsm_result,bsm_price_greeks
    use qf_cash, only: cash_dividends,cash_event_grid,apply_cash_jump,make_cash_dividends
    use qf_exercise, only: exercise_schedule,exercise_event_grid,make_exercise_schedule
    implicit none
    private
    real(dp), parameter :: theta_hv=.5_dp+sqrt(3._dp)/6
    type, public :: cir_parameters
        real(dp) :: initial_rate, mean_reversion, long_run_rate, rate_vol, rho
    end type
    ! end_time(i) is the right endpoint of regime i, starting at time zero.
    type, public :: cir_equity_market
        private
        real(dp), allocatable :: end_time(:),yield(:),vol(:)
    end type
    type, public :: cir_equity_result
        real(dp) :: price,delta,gamma,rate_max
        integer :: status,steps
        real(dp) :: theta=0._dp
    end type
    public :: cir_bond_discount,cir_equity_price,cash_dividends,exercise_schedule
    public :: make_cash_dividends,make_exercise_schedule,make_cir_equity_market,cir_equity_term_price
contains
    pure subroutine make_cir_equity_market(end_time,yield,vol,market,status)
        real(dp), intent(in) :: end_time(:),yield(:),vol(:)
        type(cir_equity_market), intent(out) :: market
        integer, intent(out) :: status
        integer :: n
        status=qf_invalid
        n=size(end_time)
        if (n<1.or.n>4096.or.size(yield)/=n.or.size(vol)/=n) return
        if (.not.all(ieee_is_finite(end_time)).or..not.all(ieee_is_finite(yield)).or..not.all(ieee_is_finite(vol))) return
        if (end_time(1)<=0.or.any(end_time(2:n)<=end_time(1:n-1))) return
        if (any(abs(yield)>.5_dp).or.any(vol<0).or.any(vol>2)) return
        market%end_time=end_time
        market%yield=yield
        market%vol=vol
        status=qf_ok
    end subroutine

    pure elemental function cir_equity_term_price(side,spot,strike,t,p,market,american,exercise,dividends,before_cash, &
                                                   spot_steps,rate_steps,time_steps,domain_scale) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t
        type(cir_parameters), intent(in) :: p
        type(cir_equity_market), intent(in) :: market
        logical, intent(in), optional :: american,before_cash
        type(exercise_schedule), intent(in), optional :: exercise
        type(cash_dividends), intent(in), optional :: dividends
        integer, intent(in), optional :: spot_steps,rate_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cir_equity_result) :: out
        call solve_grid(side,spot,strike,t,0._dp,0._dp,p,american,exercise,dividends,before_cash, &
                        spot_steps,rate_steps,time_steps,domain_scale,out,market)
    end function

    pure function market_integral(market,flat,a,b,variance) result(v)
        type(cir_equity_market), intent(in), optional :: market
        real(dp), intent(in) :: flat,a,b
        logical, intent(in) :: variance
        real(dp) :: v,left,width
        integer :: i
        if (.not.present(market)) then
            v=flat*max(0._dp,b-a)
            return
        end if
        v=0
        left=0
        do i=1,size(market%end_time)
            width=min(b,market%end_time(i))-max(a,left)
            if (width>0) then
                if (variance) then
                    v=v+width*market%vol(i)**2
                else
                    v=v+width*market%yield(i)
                end if
            end if
            left=market%end_time(i)
            if (left>=b) exit
        end do
    end function

    pure elemental logical function valid_cir(p) result(ok)
        type(cir_parameters), intent(in) :: p
        ok=.false.
        if (.not.all(ieee_is_finite([p%initial_rate,p%mean_reversion,p%long_run_rate,p%rate_vol,p%rho]))) return
        if (min(p%initial_rate,p%mean_reversion,p%long_run_rate,p%rate_vol)<0) return
        if (max(p%initial_rate,p%long_run_rate)>1.or.p%mean_reversion>20.or.p%rate_vol>2.or.abs(p%rho)>=1) return
        ok=.true.
    end function

    pure elemental function cir_bond_discount(t,p) result(df)
        real(dp), intent(in) :: t
        type(cir_parameters), intent(in) :: p
        real(dp) :: df
        df=ieee_value(0._dp,ieee_quiet_nan)
        if (.not.valid_cir(p).or..not.ieee_is_finite(t)) return
        if (t<0.or.t>30) return
        df=discount(t,p%initial_rate,p)
    end function

    pure elemental function exp_avg(x) result(v)
        real(dp), intent(in) :: x
        real(dp) :: v
        if (x<1.e-4_dp) then
            v=1-x*(.5_dp-x*(1._dp/6-x*(1._dp/24-x/120)))
        else
            v=(1-exp(-x))/x
        end if
    end function

    pure elemental function discount(t,r,p) result(df)
        real(dp), intent(in) :: t,r
        type(cir_parameters), intent(in) :: p
        real(dp) :: df,k,g,h,b,rat,d,z,zlog
        k=p%mean_reversion
        if (p%rate_vol==0) then
            df=exp(-t*(r*exp_avg(k*t)+p%long_run_rate*(1-exp_avg(k*t))))
            return
        end if
        g=sqrt(k*k+2*p%rate_vol**2)
        if (g<=tiny(1._dp)) then
            df=exp(-r*t)
            return
        end if
        h=t*exp_avg(g*t)
        z=(p%rate_vol**2/(g+k))*h
        d=1-z
        b=h/d
        if (z<1.e-4_dp) then
            zlog=1+z*(.5_dp+z*(1._dp/3+z*(.25_dp+.2_dp*z)))
        else
            zlog=-log(d)/z
        end if
        rat=2*k/(g+k)
        df=exp(p%long_run_rate*rat*(h*zlog-t)-b*r)
    end function

    pure elemental function cir_equity_price(side,spot,strike,t,q,vol,p,american,exercise,dividends,before_cash, &
                                              spot_steps,rate_steps,time_steps,domain_scale) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t,q,vol
        type(cir_parameters), intent(in) :: p
        logical, intent(in), optional :: american,before_cash
        type(exercise_schedule), intent(in), optional :: exercise
        type(cash_dividends), intent(in), optional :: dividends
        integer, intent(in), optional :: spot_steps,rate_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cir_equity_result) :: out
        call solve_grid(side,spot,strike,t,q,vol,p,american,exercise,dividends,before_cash, &
                        spot_steps,rate_steps,time_steps,domain_scale,out)
    end function

    pure subroutine solve_grid(side,spot,strike,t,q,vol,p,american,exercise,dividends,before_cash, &
                               spot_steps,rate_steps,time_steps,domain_scale,out,market)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,t,q,vol
        type(cir_parameters), intent(in) :: p
        logical, intent(in), optional :: american,before_cash
        type(exercise_schedule), intent(in), optional :: exercise
        type(cash_dividends), intent(in), optional :: dividends
        integer, intent(in), optional :: spot_steps,rate_steps,time_steps
        real(dp), intent(in), optional :: domain_scale
        type(cir_equity_result), intent(out) :: out
        type(cir_equity_market), intent(in), optional :: market
        real(dp), allocatable :: x(:),s(:),rates(:),payoff(:),avg(:),dec(:),cts(:),cash(:),post(:)
        real(dp), allocatable :: wx(:,:),wr(:,:),ax(:,:,:),ar(:,:),fx(:,:,:),fr(:,:),left(:),right(:)
        real(dp), allocatable :: u(:,:),au(:,:),by(:,:),y(:,:),ay(:,:)
        real(dp) :: nan,scale,k,h,z,rmax,rvar,e,prev,next,et,ct,dt,now,start,bound_time,zero
        real(dp) :: df,fwd,kdx,kdxx,value(3),der(3),sec(3),v,div
        real(dp) :: qi,vi,q0,v0,totalq,totalv,vb,qmax,regime_end,end_rate,tprev(3),theta_dt
        integer :: nm,regime
        integer :: nx,nr,nt,i,j,jr,ix,ne,nc,ns,m,status,damp,joff,evals
        logical :: am,before,decision,drop,ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=cir_equity_result(nan,nan,nan,nan,qf_invalid,0,nan)
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([spot,strike,t,q,vol])).or..not.valid_cir(p)) return
        if (min(spot,strike)<1.e-40_dp.or.max(spot,strike)>1.e40_dp) return
        if (t<0.or.t>15.or.abs(q)>.5_dp.or.vol<0.or.vol>2) return
        nm=0
        qi=q
        vi=vol
        q0=q
        v0=vol
        qmax=abs(q)
        if (present(market)) then
            if (.not.allocated(market%end_time)) return
            if (t>market%end_time(size(market%end_time))) return
            nm=count(market%end_time<t)
            q0=market%yield(1)
            v0=market%vol(1)
            qmax=maxval(abs(market%yield(:nm+1)))
        end if
        totalq=market_integral(market,q,0._dp,t,.false.)
        totalv=market_integral(market,vol*vol,0._dp,t,.true.)
        k=strike/spot
        if (k<.05_dp.or.k>20) return
        am=.false.
        before=.true.
        if (present(american)) am=american
        if (present(before_cash)) before=before_cash
        if (am.and.present(exercise)) return
        if (t==0) then
            if (present(exercise).or.present(dividends)) return
            out%price=max(0._dp,real(side,dp)*(spot-strike))
            out%status=qf_expired
            return
        end if
        call cash_event_grid(dividends,t,spot,dec,cash,status,cts)
        if (status/=qf_ok) return
        if (any(cash>10)) return
        if (present(exercise)) then
            call exercise_event_grid(exercise,t,dec,status)
            if (status/=qf_ok) return
            dec=t-dec
        else
            dec=[real(dp)::]
        end if
        nx=240
        nr=64
        nt=240
        scale=1
        if (present(spot_steps)) nx=spot_steps
        if (present(rate_steps)) nr=rate_steps
        if (present(time_steps)) nt=time_steps
        if (present(domain_scale)) scale=domain_scale
        if (.not.ieee_is_finite(scale)) return
        if (nx<32.or.nx>1600.or.nr<12.or.nr>500.or.nt<16.or.nt>4000) return
        if (scale<.8_dp.or.scale>2) return
        if (real(nx,dp)*nr*(nt+size(dec)+size(cts)+nm)>6.e8_dp) return
        if (.not.am.and.size(dec)==0.and.size(cash)==0.and.(p%rate_vol==0.or. &
            (p%initial_rate==0.and.p%mean_reversion*p%long_run_rate==0))) then
            block
                type(bsm_result) :: r
                df=discount(t,p%initial_rate,p)
                fwd=-log(df)/t
                vb=vol
                qi=q
                if (present(market)) then
                    qi=totalq/t
                    vb=sqrt(totalv/t)
                end if
                r=bsm_price_greeks(side,spot,strike,t,fwd,qi,vb)
                out=cir_equity_result(r%price,r%delta,r%gamma,p%initial_rate,r%status,0,nan)
                end_rate=p%long_run_rate+(p%initial_rate-p%long_run_rate)*exp(-p%mean_reversion*t)
                if (r%status==qf_ok.and.all(ieee_is_finite([r%delta,r%gamma]))) then
                    out%theta=q0*spot*r%delta-end_rate*(spot*r%delta-r%price)-.5_dp*v0**2*spot**2*r%gamma
                end if
            end block
            return
        end if
        if (mod(nx,2)/=0) nx=nx+1
        ix=nx/2
        h=scale*max(1.45_dp,abs(log(k))+.9_dp,8*sqrt(totalv)+(qmax+max(p%long_run_rate,p%initial_rate))*t)
        if (h>80) return
        ! CIR variance at maturity; enlarge the domain for low kappa and a
        ! skewed high-rate tail. Rate nodes start at the true lower endpoint.
        z=p%mean_reversion*t
        e=exp(-z)
        rvar=p%rate_vol**2*t*exp_avg(z)*(p%initial_rate*e+.5_dp*p%long_run_rate*(1-e))
        rmax=max(.035_dp,1.3_dp*max(p%initial_rate,p%long_run_rate)+10*sqrt(rvar), &
                 2*p%rate_vol**2*t*exp_avg(z))*scale
        out%rate_max=rmax
        out%status=qf_no_convergence
        allocate(x(0:nx),s(0:nx),rates(0:nr),payoff(0:nx),avg(0:nx),post(0:nx))
        allocate(wx(3,0:nx),wr(3,0:nr),ax(3,0:nx,0:nr),ar(3,0:nr),fx(2,0:nx,0:nr),fr(2,0:nr),left(0:nr),right(0:nr))
        allocate(u(0:nx,0:nr),au(0:nx,0:nr),by(0:nx,0:nr),y(0:nx,0:nr),ay(0:nx,0:nr))
        do i=0,nx
            z=real(i-ix,dp)/ix
            x(i)=h*z*(.35_dp+.65_dp*z*z)
        end do
        s=exp(x)
        do j=0,nr
            z=real(j,dp)/nr
            rates(j)=rmax*z*z
        end do
        payoff=max(0._dp,real(side,dp)*(s-k))
        avg=payoff
        do i=1,nx-1
            avg(i)=averaged_payoff(side,.5_dp*(x(i-1)+x(i)),.5_dp*(x(i)+x(i+1)),log(k),k)
        end do
        do j=0,nr
            u(:,j)=avg
        end do
        jr=max(0,min(nr-2,count(rates<p%initial_rate)-1))
        theta_dt=0
        regime=nm+1
        if (present(market)) then
            qi=market%yield(regime)
            vi=market%vol(regime)
        end if
        call operators(x,rates,p,vi,qi,ax,ar,wx,wr)
        ne=size(dec)
        nc=size(cts)
        prev=t
        damp=2
        evals=0
        do
            et=-1
            ct=-1
            if (ne>0) et=dec(ne)
            if (nc>0) ct=cts(nc)
            regime_end=0
            if (regime>1) regime_end=market%end_time(regime-1)
            next=max(0._dp,et,ct,regime_end)
            ! Do not introduce a sub-roundoff extra interval for a coincident event.
            if (regime_end>0.and.abs(regime_end-next)<=16*epsilon(t)*t) next=regime_end
            decision=et>=0.and.abs(et-next)<=16*epsilon(t)*t
            drop=ct>=0.and.abs(ct-next)<=16*epsilon(t)*t
            ns=ceiling((prev-next)/t*nt-1.e-12_dp)
            if (prev>next) ns=max(1,ns)
            start=prev
            do m=1,ns
                now=next+(prev-next)*real(ns-m,dp)/ns
                if (next==0.and.m==ns) then
                    tprev=u(ix,jr:jr+2)
                    theta_dt=start
                end if
                if (damp>0) then
                    ! Two first-order halfsteps near a kink or remap.
                    dt=.5_dp*(start-now)
                    do joff=1,2
                        bound_time=start-joff*dt
                        call boundaries(side,s(0),s(nx),k,bound_time,t,q,p,rates,am,dec,cts,cash,left,right,market)
                        call advance(u,au,by,y,ay,x,rates,ax,ar,wx,wr,fx,fr,left,right,dt,p%rho*vi*p%rate_vol,.true.,ok)
                        if (.not.ok) return
                        evals=evals+1
                    end do
                    damp=damp-1
                else
                    dt=start-now
                    call boundaries(side,s(0),s(nx),k,now,t,q,p,rates,am,dec,cts,cash,left,right,market)
                    call advance(u,au,by,y,ay,x,rates,ax,ar,wx,wr,fx,fr,left,right,dt,p%rho*vi*p%rate_vol,.false.,ok)
                    if (.not.ok) return
                    evals=evals+1
                end if
                if (am.and..not.(m==ns.and.drop)) then
                    do j=0,nr
                        u(:,j)=max(u(:,j),payoff)
                    end do
                end if
                start=now
            end do
            if (drop) then
                div=cash(nc)
                do j=0,nr
                    if ((am.or.decision).and..not.before) u(:,j)=max(u(:,j),payoff)
                    zero=0
                    if (side==qf_put) then
                        bound_time=next_decision(next,t,dec)
                        if (am.or.(decision.and..not.before)) bound_time=next
                        zero=k*discount(max(0._dp,bound_time-next),rates(j),p)
                    end if
                    call apply_cash_jump(side,s,payoff,k,rates(j),t-next,div,(am.or.decision).and.before,u(:,j),post,zero)
                end do
                nc=nc-1
                damp=1
            else if (decision) then
                do j=0,nr
                    u(:,j)=max(u(:,j),payoff)
                end do
            end if
            if (decision) ne=ne-1
            if (next==0) exit
            if (regime>1.and.next==regime_end) then
                regime=regime-1
                qi=market%yield(regime)
                vi=market%vol(regime)
                call operators(x,rates,p,vi,qi,ax,ar,wx,wr)
            end if
            prev=next
        end do
        if (.not.all(ieee_is_finite(u))) return
        kdx=x(ix+1)-x(ix)
        kdxx=kdx*kdx
        do j=1,3
            i=jr+j-1
            value(j)=u(ix,i)
            der(j)=(u(ix+1,i)-u(ix-1,i))/(2*kdx)
            sec(j)=(u(ix+1,i)+u(ix-1,i)-2*u(ix,i))/kdxx
        end do
        v=interp3(rates(jr:jr+2),value,p%initial_rate)
        if (v < -1.e-8_dp.or.v>max(exp(qmax*t),k)*1.001_dp) return
        out%price=spot*max(0._dp,v)
        out%delta=interp3(rates(jr:jr+2),der,p%initial_rate)
        out%gamma=(interp3(rates(jr:jr+2),sec,p%initial_rate)-out%delta)/spot
        if (theta_dt>0) out%theta=spot*interp3(rates(jr:jr+2),tprev-value,p%initial_rate)/theta_dt
        out%status=qf_ok
        out%steps=evals
    end subroutine

    pure elemental function averaged_payoff(side,l,r,lk,k) result(v)
        integer, intent(in) :: side
        real(dp), intent(in) :: l,r,lk,k
        real(dp) :: v,a,b
        if (side==qf_call) then
            a=min(r,max(l,lk))
            v=(exp(r)-exp(a)-k*(r-a))/(r-l)
        else
            b=max(l,min(r,lk))
            v=(k*(b-l)-exp(b)+exp(l))/(r-l)
        end if
        v=max(0._dp,v)
    end function

    pure subroutine operators(x,r,p,vol,q,ax,ar,wx,wr)
        real(dp), intent(in) :: x(0:),r(0:),vol,q
        type(cir_parameters), intent(in) :: p
        real(dp), intent(out) :: ax(:,0:,0:),ar(:,0:),wx(:,0:),wr(:,0:)
        integer :: i,j,n,m
        real(dp) :: l,h
        n=ubound(x,1)
        m=ubound(r,1)
        ax=0
        ar=0
        wx=0
        wr=0
        do i=1,n-1
            l=x(i)-x(i-1)
            h=x(i+1)-x(i)
            call derivative(l,h,wx(:,i))
            do j=0,m
                call coeff(l,h,r(j)-q-.5_dp*vol*vol,.5_dp*vol*vol,.5_dp*r(j),wx(:,i),ax(:,i,j))
            end do
        end do
        do j=1,m-1
            l=r(j)-r(j-1)
            h=r(j+1)-r(j)
            call derivative(l,h,wr(:,j))
            call coeff(l,h,p%mean_reversion*(p%long_run_rate-r(j)),.5_dp*p%rate_vol**2*r(j), &
                       .5_dp*r(j),wr(:,j),ar(:,j))
        end do
        ar(3,0)=p%mean_reversion*p%long_run_rate/r(1)
        ar(2,0)=-ar(3,0)
        ar(1,m)=max(0._dp,p%mean_reversion*(r(m)-p%long_run_rate))/(r(m)-r(m-1))
        ar(2,m)=-ar(1,m)-.5_dp*r(m)
    end subroutine

    pure subroutine derivative(l,r,w)
        real(dp), intent(in) :: l,r
        real(dp), intent(out) :: w(3)
        w(1)=-r/(l*(l+r))
        w(3)=l/(r*(l+r))
        w(2)=-w(1)-w(3)
    end subroutine

    pure subroutine coeff(l,r,mu,diff,kill,w,a)
        real(dp), intent(in) :: l,r,mu,diff,kill,w(3)
        real(dp), intent(out) :: a(3)
        a(1)=2*diff/(l*(l+r))+mu*w(1)
        a(3)=2*diff/(r*(l+r))+mu*w(3)
        if (min(a(1),a(3))<0) then
            a(1)=2*diff/(l*(l+r))+max(-mu,0._dp)/l
            a(3)=2*diff/(r*(l+r))+max(mu,0._dp)/r
        end if
        a(2)=-a(1)-a(3)-kill
    end subroutine

    pure subroutine apply(u,r,ax,ar,wx,wr,cross,v)
        real(dp), intent(in) :: u(0:,0:),r(0:),ax(:,0:,0:),ar(:,0:),wx(:,0:),wr(:,0:),cross
        real(dp), intent(out) :: v(0:,0:)
        real(dp) :: c,mixed
        integer :: i,j,n,m,a
        n=ubound(u,1)
        m=ubound(u,2)
        v=0
        do j=0,m
            do i=1,n-1
                v(i,j)=dot_product(ax(:,i,j),u(i-1:i+1,j))+ar(2,j)*u(i,j)
                if (j>0) v(i,j)=v(i,j)+ar(1,j)*u(i,j-1)
                if (j<m) v(i,j)=v(i,j)+ar(3,j)*u(i,j+1)
            end do
        end do
        if (cross==0) return
        do j=1,m-1
            c=cross*sqrt(r(j))
            do i=1,n-1
                mixed=0
                do a=-1,1
                    mixed=mixed+wr(2+a,j)*dot_product(wx(:,i),u(i-1:i+1,j+a))
                end do
                v(i,j)=v(i,j)+c*mixed
            end do
        end do
    end subroutine

    pure subroutine advance(u,au,by,y,ay,x,r,ax,ar,wx,wr,fx,fr,left,right,dt,cross,damp,ok)
        real(dp), intent(inout) :: u(0:,0:)
        real(dp), intent(out) :: au(0:,0:),by(0:,0:),y(0:,0:),ay(0:,0:),fx(:,0:,0:),fr(:,0:)
        real(dp), intent(in) :: x(0:),r(0:),ax(:,0:,0:),ar(:,0:),wx(:,0:),wr(:,0:),left(0:),right(0:),dt,cross
        logical, intent(in) :: damp
        logical, intent(out) :: ok
        real(dp) :: w
        integer :: j,n
        n=ubound(x,1)
        w=merge(dt,theta_hv*dt,damp)
        do j=0,ubound(r,1)
            call factors(ax(:,:,j),w,fx(:,:,j),1,n-1,ok)
            if (.not.ok) return
        end do
        call factors(ar,w,fr,0,ubound(r,1),ok)
        if (.not.ok) return
        call apply(u,r,ax,ar,wx,wr,cross,au)
        by=u+dt*au
        y=by
        call sweeps(y,u,ax,ar,fx,fr,left,right,w)
        if (.not.damp) then
            call apply(y,r,ax,ar,wx,wr,cross,ay)
            by=by+.5_dp*dt*(ay-au)
            call sweeps(by,y,ax,ar,fx,fr,left,right,w)
            u=by
        else
            u=y
        end if
        ok=all(ieee_is_finite(u))
    end subroutine

    pure subroutine factors(a,dt,c,lo,hi,ok)
        real(dp), intent(in) :: a(:,0:),dt
        real(dp), intent(out) :: c(:,0:)
        integer, intent(in) :: lo,hi
        logical, intent(out) :: ok
        integer :: i
        real(dp) :: old,piv
        old=0
        ok=.false.
        do i=lo,hi
            piv=1-dt*a(2,i)+dt*a(1,i)*old
            if (piv<=64*epsilon(1._dp)) return
            c(1,i)=1/piv
            c(2,i)=-dt*a(3,i)*c(1,i)
            old=c(2,i)
        end do
        ok=.true.
    end subroutine

    pure subroutine sweeps(y,u,ax,ar,fx,fr,left,right,dt)
        real(dp), intent(inout) :: y(0:,0:)
        real(dp), intent(in) :: u(0:,0:),ax(:,0:,0:),ar(:,0:),fx(:,0:,0:),fr(:,0:),left(0:),right(0:),dt
        real(dp) :: rhs
        integer :: i,j,n,m
        n=ubound(y,1)
        m=ubound(y,2)
        do j=0,m
            y(0,j)=left(j)
            y(n,j)=right(j)
            do i=1,n-1
                rhs=y(i,j)-dt*dot_product(ax(:,i,j),u(i-1:i+1,j))
                y(i,j)=fx(1,i,j)*(rhs+dt*ax(1,i,j)*y(i-1,j))
            end do
            do i=n-1,1,-1
                y(i,j)=y(i,j)-fx(2,i,j)*y(i+1,j)
            end do
        end do
        do j=0,m
            do i=1,n-1
                rhs=y(i,j)-dt*ar(2,j)*u(i,j)
                if (j<m) rhs=rhs-dt*ar(3,j)*u(i,j+1)
                if (j>0) rhs=rhs+dt*ar(1,j)*(y(i,j-1)-u(i,j-1))
                y(i,j)=fr(1,j)*rhs
            end do
        end do
        do j=m-1,0,-1
            y(1:n-1,j)=y(1:n-1,j)-fr(2,j)*y(1:n-1,j+1)
        end do
    end subroutine

    pure subroutine boundaries(side,slo,shi,k,now,t,q,p,r,am,dates,cts,cash,left,right,market)
        integer, intent(in) :: side
        real(dp), intent(in) :: slo,shi,k,now,t,q,r(0:),dates(:),cts(:),cash(:)
        type(cir_parameters), intent(in) :: p
        logical, intent(in) :: am
        real(dp), intent(out) :: left(0:),right(0:)
        type(cir_equity_market), intent(in), optional :: market
        real(dp) :: near,far,adjust(0:ubound(r,1)),tau,u,pv_yield
        integer :: i
        far=t
        near=next_decision(now,t,dates)
        if (am) near=now
        left=0
        right=0
        if (side==qf_put) then
            u=max(0._dp,near-now)
            left=max(0._dp,k*discount(u,r,p)-slo*exp(-market_integral(market,q,now,near,.false.)))
            return
        end if
        tau=max(0._dp,far-now)
        adjust=0
        do i=1,size(cts)
            if (cts(i)<=now+16*epsilon(t)*t) cycle
            u=max(0._dp,cts(i)-now)
            pv_yield=exp(-market_integral(market,q,cts(i),far,.false.))
            adjust=adjust+cash(i)*discount(u,r,p)*pv_yield
        end do
        right=max(0._dp,shi*exp(-market_integral(market,q,now,far,.false.))-adjust-k*discount(tau,r,p))
        if (near<far) then
            tau=max(0._dp,near-now)
            adjust=0
            do i=1,size(cts)
                if (cts(i)>=near) exit
                if (cts(i)<=now+16*epsilon(t)*t) cycle
                u=max(0._dp,cts(i)-now)
                pv_yield=exp(-market_integral(market,q,cts(i),near,.false.))
                adjust=adjust+cash(i)*discount(u,r,p)*pv_yield
            end do
            right=max(right,shi*exp(-market_integral(market,q,now,near,.false.))-adjust-k*discount(tau,r,p))
        end if
    end subroutine

    pure function next_decision(now,t,dates) result(next)
        real(dp), intent(in) :: now,t,dates(:)
        real(dp) :: next
        integer :: i
        next=t
        do i=1,size(dates)
            if (dates(i)<=now+16*epsilon(t)*t) cycle
            next=dates(i)
            return
        end do
    end function

    pure function interp3(x,u,z) result(v)
        real(dp), intent(in) :: x(3),u(3),z
        real(dp) :: v,a,b
        a=(u(2)-u(1))/(x(2)-x(1))
        b=(u(3)-u(2))/(x(3)-x(2))
        v=u(1)+(z-x(1))*(a+(z-x(2))*(b-a)/(x(3)-x(1)))
    end function
end module
