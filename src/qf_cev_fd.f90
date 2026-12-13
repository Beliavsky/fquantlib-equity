! Native one-factor CEV grid, validated against (not copied from) QuantLib.
module qf_cev_fd
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_ill_conditioned
    use qf_cash, only: cash_dividends,cash_event_grid,merge_cash_decisions
    implicit none
    private
    type, public :: cev_grid_result
        real(dp) :: price
        integer :: status
    end type
    public :: cev_fd_strip,cev_spot_fd_strip
contains
    pure function cev_fd_strip(side,f0,strike,t,alpha,beta,r,space_steps,time_steps,american,exercise_times) result(out)
        integer, intent(in) :: side(:),space_steps,time_steps
        real(dp), intent(in) :: f0,strike(:),t,alpha,beta,r
        logical, optional, intent(in) :: american
        real(dp), optional, intent(in) :: exercise_times(:)
        type(cev_grid_result) :: out(size(strike))
        out=solve_strip(side,f0,strike,t,alpha,beta,r,r,space_steps,time_steps,american,exercise_times)
    end function cev_fd_strip

    pure function cev_spot_fd_strip(side,spot,strike,t,alpha,beta,r,q,space_steps,time_steps,american, &
        exercise_times,dividends,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:),space_steps,time_steps
        real(dp), intent(in) :: spot,strike(:),t,alpha,beta,r,q
        logical, optional, intent(in) :: american
        real(dp), optional, intent(in) :: exercise_times(:)
        type(cev_grid_result) :: out(size(strike))
        type(cash_dividends), optional, intent(in) :: dividends
        logical, optional, intent(in) :: exercise_before_cash,expiry_before_cash
        out=solve_strip(side,spot,strike,t,alpha,beta,r,q,space_steps,time_steps,american,exercise_times, &
            dividends,exercise_before_cash,expiry_before_cash)
    end function cev_spot_fd_strip

    pure function solve_strip(side,s0,strike,t,alpha,beta,r,q,m,n,american,exercise_times, &
        dividends,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:),m,n
        real(dp), intent(in) :: s0,strike(:),t,alpha,beta,r,q
        logical, optional, intent(in) :: american
        real(dp), optional, intent(in) :: exercise_times(:)
        type(cev_grid_result) :: out(size(strike))
        type(cash_dividends), optional, intent(in) :: dividends
        logical, optional, intent(in) :: exercise_before_cash,expiry_before_cash
        real(dp), allocatable :: dates(:),edges(:),x(:),k(:),left(:),right(:),diag(:),state(:,:),payoff(:,:)
        real(dp), allocatable :: drops(:),cash(:),cash_times(:),raw_times(:),used_times(:)
        integer, allocatable :: tags(:)
        logical, allocatable :: flags(:)
        real(dp) :: scale,gap
        real(dp) :: nan,vol,b,g,xmax,ref,width,w,dl,dr,u,v,h,t1,t2,dt,s
        integer :: i,j,seg,steps,step,nc,imid,nd,stat,ne
        logical :: am,project,ok,before,with_cash
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=cev_grid_result(nan,qf_invalid)
        nc=size(strike)
        if (nc<1 .or. nc>512 .or. size(side)/=nc) return
        if (m<40 .or. m>6000 .or. n<4 .or. n>20000) return
        if (.not. all(ieee_is_finite([s0,t,alpha,beta,r,q]))) return
        if (.not. all(ieee_is_finite(strike))) return
        if (s0<0 .or. s0>1.e12_dp .or. (s0>0 .and. s0<1.e-12_dp) .or. &
            any(strike<0) .or. any(strike>1.e12_dp)) return
        if (any(side/=qf_call .and. side/=qf_put)) return
        if (t<0 .or. t>20 .or. min(alpha,beta)<0 .or. alpha>1.e12_dp .or. beta>1 .or. max(abs(r),abs(q))>1) return
        if (abs((r-q)*t)>8) return
        am=.false.
        if (present(american)) am=american
        if (present(exercise_times)) then
            nd=size(exercise_times)
            if (nd>1024) return
            if (nd>0) then
                if (am .or. .not. all(ieee_is_finite(exercise_times))) return
                if (exercise_times(1)<0 .or. exercise_times(nd)>t) return
                if (any(exercise_times(2:nd)<=exercise_times(1:nd-1))) return
            end if
            dates=exercise_times
        else
            dates=[real(dp)::]
        end if
        scale=1
        if (s0>0) scale=s0
        call cash_event_grid(dividends,t,scale,raw_times,cash,stat,cash_times,allow_at_maturity=.true.)
        if (stat/=qf_ok) return
        nd=size(cash)
        if (nd>0) then
            if (cash_times(nd)==t) then
                if (.not. present(expiry_before_cash)) return
                if (expiry_before_cash) then
                    cash=cash(:nd-1)
                    cash_times=cash_times(:nd-1)
                end if
            end if
        end if
        if (sum(cash)>50) return
        with_cash=size(cash)>0
        before=.true.
        if (present(exercise_before_cash)) before=exercise_before_cash
        used_times=[0._dp,pack(dates,dates>0 .and. dates<t),t]
        if (with_cash) then
            gap=32*epsilon(t)*t
            if (any(used_times(2:)-used_times(:size(used_times)-1)<=gap)) return
            call merge_cash_decisions(used_times,cash_times,cash,edges,drops,tags)
            ne=size(edges)
            if (any(edges(2:)-edges(:ne-1)<=gap)) return
            flags=tags>1
            flags(1)=any(dates==0)
        else
            edges=used_times
            ne=size(edges)
            drops=spread(0._dp,1,ne)
            flags=spread(.true.,1,ne)
            flags(1)=any(dates==0)
        end if
        if (t==0 .or. s0==0 .or. alpha==0) then
            do j=1,nc
                if (with_cash) then
                    h=scale*cash_limit(side(j),s0/scale,strike(j)/scale,0._dp,r,q,am, &
                        edges(2:),drops(2:),flags(2:),before)
                    if (flags(1)) h=max(h,intrinsic_present(side(j),s0,strike(j),0._dp,r,q))
                else
                    h=boundary(side(j),s0,strike(j),0._dp,t,r,q,am,dates)
                end if
                out(j)=cev_grid_result(h,qf_ok)
            end do
            return
        end if
        k=strike/s0
        if (any(k>50)) return
        b=r-q
        g=1-beta
        vol=alpha*s0**(-g)
        if (vol*sqrt(t)>4) return
        ref=(max(1._dp,maxval(k))+sum(cash))*exp(max(b,0._dp)*t)
        w=9*vol*sqrt(t)/ref**g
        ! Use the distance to the high boundary in diffusion coordinates.
        if (g*w<1.e-5_dp) then
            width=w*(1-g*w*(.5_dp-g*w/3))
        else
            width=log(1+g*w)/g
        end if
        if (width>18) then
            out%status=qf_ill_conditioned
            return
        end if
        xmax=max(1.35_dp,ref*exp(width))
        allocate(x(0:m),left(m-1),right(m-1),diag(m-1),state(0:m,nc),payoff(0:m,nc))
        imid=m/2
        w=max(.015_dp,min(.35_dp,vol*sqrt(t)))
        do i=0,imid
            x(i)=1-w*sinh(asinh(1/w)*(imid-i)/imid)
        end do
        do i=imid+1,m
            x(i)=1+w*sinh(asinh((xmax-1)/w)*(i-imid)/(m-imid))
        end do
        x(0)=0
        x(m)=xmax
        do i=1,m-1
            dl=x(i)-x(i-1)
            dr=x(i+1)-x(i)
            u=vol**2*x(i)**(2*beta)
            v=b*x(i)
            left(i)=(u-v*dr)/(dl*(dl+dr))
            right(i)=(u+v*dl)/(dr*(dl+dr))
            if (min(left(i),right(i))<0) then
                ! Preserve nonnegative off-diagonals where centered drift is too strong.
                left(i)=u/(dl*(dl+dr))+max(0._dp,-v)/dl
                right(i)=u/(dr*(dl+dr))+max(0._dp,v)/dr
            end if
            diag(i)=-left(i)-right(i)-r
        end do
        do j=1,nc
            payoff(:,j)=max(0._dp,side(j)*(x-k(j)))
        end do
        state=payoff
        if (drops(ne)>0) then
            call remap_cash(state,x,drops(ne))
            if (am) state=max(state,payoff)
        end if
        do seg=ne,2,-1
            t2=edges(seg)
            t1=edges(seg-1)
            h=t2-t1
            steps=max(1,ceiling(n*(h/t)),ceiling(4*abs(r)*h))
            dt=h/steps
            do step=1,steps
                s=t2-step*dt
                if (step==steps) s=t1
                if (step==1) then
                    call advance(state,x,k,side,left,diag,right,s+.5_dp*dt,t,t2,r,q,.5_dp*dt,1._dp,am,dates, &
                        with_cash,edges(seg:),drops(seg:),flags(seg:),before,ok)
                    if (.not. ok) exit
                    if (am) state=max(state,payoff)
                    call advance(state,x,k,side,left,diag,right,s,t,t2,r,q,.5_dp*dt,1._dp,am,dates, &
                        with_cash,edges(seg:),drops(seg:),flags(seg:),before,ok)
                else
                    call advance(state,x,k,side,left,diag,right,s,t,t2,r,q,dt,.5_dp,am,dates, &
                        with_cash,edges(seg:),drops(seg:),flags(seg:),before,ok)
                end if
                if (.not. ok) exit
                if (am) state=max(state,payoff)
            end do
            if (.not. ok) then
                out%status=qf_ill_conditioned
                return
            end if
            ! At a cash knot the PDE above returns the post-drop continuation.
            ! A post-drop exercise is evaluated before taking the backward jump.
            project=flags(seg-1) .or. am
            if (drops(seg-1)>0) then
                if (project .and. .not. before) state=max(state,payoff)
                call remap_cash(state,x,drops(seg-1))
                if (project .and. (before .or. am)) state=max(state,payoff)
            else if (project) then
                state=max(state,payoff)
            end if
        end do
        do j=1,nc
            out(j)=cev_grid_result(s0*max(0._dp,state(imid,j)),qf_ok)
        end do
    end function solve_strip

    pure subroutine advance(state,x,k,side,l,d,rgt,now,expiry,next,r,q,dt,theta,am,dates, &
        with_cash,nodes,jumps,flags,before,ok)
        real(dp), intent(inout) :: state(0:,:)
        real(dp), intent(in) :: x(0:),k(:),l(:),d(:),rgt(:),now,expiry,next,r,q,dt,theta,dates(:)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: nodes(:),jumps(:)
        logical, intent(in) :: am,with_cash,flags(:),before
        logical, intent(out) :: ok
        real(dp) :: inv(size(l)),up(size(l)),lower(size(l)),rhs(size(l)),active(size(dates))
        real(dp) :: piv,z,w,lo,hi
        integer :: j,i,m,p
        m=size(x)-1
        z=theta*dt
        w=(1-theta)*dt
        ok=.false.
        lower=-z*l
        do i=1,m-1
            piv=1-z*d(i)
            if (i>1) piv=piv-lower(i)*up(i-1)
            if (piv<=1.e-13_dp) return
            inv(i)=1/piv
            up(i)=-z*rgt(i)*inv(i)
        end do
        p=count(dates>=next)
        active(:p)=pack(dates,dates>=next)
        do j=1,size(k)
            if (with_cash) then
                lo=cash_limit(side(j),0._dp,k(j),now,r,q,am,nodes,jumps,flags,before)
                hi=cash_limit(side(j),x(m),k(j),now,r,q,am,nodes,jumps,flags,before)
            else
                lo=boundary(side(j),0._dp,k(j),now,expiry,r,q,am,active(:p))
                hi=boundary(side(j),x(m),k(j),now,expiry,r,q,am,active(:p))
            end if
            rhs=state(1:m-1,j)+w*(l*state(0:m-2,j)+d*state(1:m-1,j)+rgt*state(2:m,j))
            rhs(1)=rhs(1)+z*l(1)*lo
            rhs(m-1)=rhs(m-1)+z*rgt(m-1)*hi
            rhs(1)=rhs(1)*inv(1)
            do i=2,m-1
                rhs(i)=(rhs(i)-lower(i)*rhs(i-1))*inv(i)
            end do
            do i=m-2,1,-1
                rhs(i)=rhs(i)-up(i)*rhs(i+1)
            end do
            state(1:m-1,j)=rhs
            state(0,j)=lo
            state(m,j)=hi
        end do
        ok=all(ieee_is_finite(state))
    end subroutine advance

    pure subroutine remap_cash(state,x,drop)
        real(dp), intent(inout) :: state(0:,:)
        real(dp), intent(in) :: x(0:),drop
        real(dp) :: target,fraction
        integer :: i,j,m
        ! Descending iteration keeps all needed original rows intact.
        m=size(x)-1
        j=m-1
        do i=m,1,-1
            target=max(0._dp,x(i)-drop)
            do while (j>0)
                if (x(j)<=target) exit
                j=j-1
            end do
            fraction=(target-x(j))/(x(j+1)-x(j))
            state(i,:)=(1-fraction)*state(j,:)+fraction*state(j+1,:)
        end do
        ! x(0) is exactly zero and stays absorbing under a cash drop.
    end subroutine remap_cash

    pure function cash_limit(side,s,k,now,r,q,am,nodes,jumps,flags,before) result(value)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,now,r,q,nodes(:),jumps(:)
        logical, intent(in) :: am,flags(:),before
        real(dp) :: value,stock,prior,h,disc,pre
        integer :: i
        if (s==0) then
            value=boundary(side,0._dp,k,now,nodes(size(nodes)),r,q,am,pack(nodes,flags))
            return
        end if
        value=0
        stock=s
        prior=now
        do i=1,size(nodes)
            h=nodes(i)-prior
            if (am) value=max(value,exp(-r*(prior-now))* &
                boundary(side,stock,k,0._dp,h,r,q,.true.,[real(dp)::]))
            disc=exp(-r*(nodes(i)-now))
            pre=stock*exp((r-q)*h)
            stock=max(0._dp,pre-jumps(i))
            if (i==size(nodes)) then
                value=max(value,disc*max(0._dp,side*(stock-k)))
            else if (flags(i) .and. .not. am) then
                value=max(value,disc*max(0._dp,side*(merge(pre,stock,before)-k)))
            end if
            prior=nodes(i)
        end do
    end function cash_limit

    pure function boundary(side,s,k,now,expiry,r,q,am,dates) result(value)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,now,expiry,r,q,dates(:)
        logical, intent(in) :: am
        real(dp) :: value,h,station
        h=max(0._dp,expiry-now)
        value=intrinsic_present(side,s,k,h,r,q)
        if (am) then
            value=max(value,intrinsic_present(side,s,k,0._dp,r,q))
            if (r*q>0 .and. r/=q .and. min(s,k)>0) then
                station=(log(abs(r))+log(k)-log(abs(q))-log(s))/(r-q)
                if (station>0 .and. station<h) value=max(value,intrinsic_present(side,s,k,station,r,q))
            end if
        else if (size(dates)>0) then
            value=max(value,maxval(intrinsic_present(side,s,k,max(0._dp,dates-now),r,q)))
        end if
    end function boundary

    pure elemental real(dp) function intrinsic_present(side,s,k,h,r,q) result(value)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,h,r,q
        value=max(0._dp,side*(s*exp(-q*h)-k*exp(-r*h)))
    end function intrinsic_present
end module qf_cev_fd
