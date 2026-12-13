module qf_fd_strip
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cash, only: cash_dividends,cash_event_grid,cash_boundary
    use qf_fd, only: fd_result,fd_max_space,fd_max_time,fd_bad_grid,fd_no_convergence
    use qf_fd_mesh, only: concentrated_log_grid,multi_concentrated_log_grid,local_generator
    use qf_exercise, only: exercise_schedule,exercise_event_grid
    use qf_payoff, only: payoff_at
    use qf_tridiagonal, only: solve_variable_policy_tridiagonal
    implicit none
    private
    public :: finite_difference_strip
    integer, parameter, public :: fd_damped_cn=0,fd_trbdf2=1
    ! QuantLib v1.44 TrBDF2Scheme and FdmSchemeDesc::TrBDF2.
    ! Two stages with the same implicit matrix at alpha=2-sqrt(2).
    ! See licenses/quantlib-trbdf2.txt.
    real(dp), parameter :: tr_a=2-sqrt(2._dp),tr_b=1/(tr_a*(2-tr_a)),tr_c=-((1-tr_a)**2)*tr_b
    integer, parameter :: block_size=64
    interface finite_difference_strip
        module procedure finite_difference_strip_common,finite_difference_strip_rows
    end interface
contains
    pure function finite_difference_strip_common(side,s,k,t,r,q,vol,space_steps,time_steps, &
        american,domain_sd,dividends,time_scheme,mesh_strikes,exercise) result(out)
        integer, intent(in) :: side(:),space_steps,time_steps
        real(dp), intent(in) :: s,k(:),t,r,q,vol
        logical, intent(in), optional :: american
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: time_scheme
        real(dp), intent(in), optional :: mesh_strikes(:)
        type(fd_result) :: out(size(k))
        integer :: i
        out=finite_difference_strip_rows(side,s,k,t,r,q,[(vol,i=1,size(k))],space_steps,time_steps, &
            american,domain_sd,dividends,time_scheme,mesh_strikes,exercise)
    end function finite_difference_strip_common

    pure function finite_difference_strip_rows(side,s,k,t,r,q,vol,space_steps,time_steps, &
        american,domain_sd,dividends,time_scheme,mesh_strikes,exercise) result(out)
        integer, intent(in) :: side(:),space_steps,time_steps
        real(dp), intent(in) :: s,k(:),t,r,q,vol(:)
        logical, intent(in), optional :: american
        real(dp), intent(in), optional :: domain_sd
        type(cash_dividends), intent(in), optional :: dividends
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: time_scheme
        real(dp), intent(in), optional :: mesh_strikes(:)
        type(fd_result) :: out(size(k))
        real(dp), allocatable :: logstock(:),grid(:),values(:,:),obstacle(:,:),down(:,:),up(:,:)
        real(dp), allocatable :: coeff(:,:,:,:),rhs(:),work(:),solution(:),cash_tau(:),amount(:),w(:),post(:),kn(:)
        real(dp), allocatable :: exercise_tau(:)
        logical, allocatable :: valid(:),policy(:,:)
        integer, allocatable :: jump_index(:),positions(:)
        logical :: early,one_sided_group(block_size),fallback,ok
        real(dp) :: nan,scale,x0,cov,sd,width,focus,extreme,span,requested_dt,start,finish,h,now, &
            left_bc,right_bc,zero_bc,hm,hp,dl,dr,d1,d2,intermediate,trleft,trright,last_exercise,exercise_discount
        real(dp) :: group_vol(block_size),theta(block_size),max_rate(block_size)
        integer :: slot(block_size),g,ng
        integer :: n,mid,nd,i,j,c,stat,nevent,steps,selector,m,beg,last,it,idx,scheme,it2,nexercise

        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=fd_result(nan,nan,nan,qf_invalid,.false.,.false.,0)
        if (size(side)/=size(k) .or. size(vol)/=size(k) .or. size(k)==0) return
        if (.not. all(ieee_is_finite([s,t,r,q]))) return
        if (s<1.e-100_dp .or. s>1.e100_dp .or. t<0 .or. t>1.e6_dp) return
        if (t>0 .and. t<1.e-16_dp) return
        if (max(abs(r),abs(q))>1.e6_dp) return
        if (max(abs(r*t),abs(q*t),abs((r-q)*t))>100) return
        n=space_steps
        if (n<16 .or. n>fd_max_space .or. mod(n,2)/=0) return
        if (time_steps<1 .or. time_steps>fd_max_time) return
        scheme=fd_damped_cn
        if (present(time_scheme)) scheme=time_scheme
        if (scheme/=fd_damped_cn .and. scheme/=fd_trbdf2) return
        early=.true.
        if (present(american)) early=american
        if (present(exercise)) then
            if (present(american)) then
                if (american) return
            end if
            ! This scheduled shared route is for positive-rate, zero-carry
            ! futures without cash events. Other schedules use scalar qf_fd.
            if (r /= q .or. r < 0) return
            early=.false.
        end if
        cov=8
        if (present(domain_sd)) cov=domain_sd
        if (.not. ieee_is_finite(cov)) return
        if (cov<4 .or. cov>16) return

        allocate(valid(size(k)),stat=stat)
        if (stat/=0) return
        do i=1,size(k)
            valid(i)=ieee_is_finite(k(i)) .and. ieee_is_finite(vol(i)) .and. (side(i)==qf_call .or. side(i)==qf_put)
            if (valid(i)) valid(i)=k(i)>=1.e-100_dp .and. k(i)<=1.e100_dp .and. vol(i)>=0 .and. vol(i)<=1.e12_dp
        end do
        if (present(mesh_strikes)) then
            if (size(mesh_strikes)>16 .or. .not. all(ieee_is_finite(mesh_strikes))) return
            if (any(mesh_strikes<1.e-100_dp .or. mesh_strikes>1.e100_dp)) return
        end if
        if (.not. any(valid)) return
        scale=max(s,maxval(k,mask=valid))
        x0=s/scale
        call cash_event_grid(dividends,t,scale,cash_tau,amount,stat)
        if (stat/=qf_ok) return
        nd=size(cash_tau)
        nexercise=0
        if (present(exercise)) then
            if (nd /= 0) return
            call exercise_event_grid(exercise,t,exercise_tau,stat)
            if (stat /= qf_ok) return
            nexercise=size(exercise_tau)
        end if
        ! Deterministic rows never use a shared diffusion operator.
        do i=1,size(k)
            if (.not. valid(i)) cycle
            if (t==0 .or. vol(i)==0) then
                if (nexercise>0) then
                    out(i)%price=exp(-r*(t-exercise_tau(1)))*payoff_at(side(i),s,k(i))
                else if (nd==0) then
                    out(i)%price=cash_boundary(side(i),s,k(i),r,q,early,t,cash_tau,amount)
                else
                    out(i)%price=scale*cash_boundary(side(i),x0,k(i)/scale,r,q,early,t,cash_tau,amount)
                end if
                out(i)%status=qf_ok
                valid(i)=.false.
            else
                sd=vol(i)*sqrt(t)
                if (sd<1.e-12_dp .or. sd>32) then
                    out(i)%status=fd_bad_grid
                    valid(i)=.false.
                end if
            end if
        end do
        if (.not. any(valid)) return

        positions=pack([(i,i=1,size(k))],valid)
        requested_dt=t/time_steps
        extreme=max(abs(log(minval(k,mask=valid)/s)),abs(log(maxval(k,mask=valid)/s)))
        if (nd>0) extreme=max(extreme,log((maxval(k,mask=valid)/scale+sum(amount))/x0))
        width=.025_dp
        do j=1,size(positions)
            i=positions(j)
            sd=vol(i)*sqrt(t)
            span=abs((r-q-vol(i)*vol(i)/2)*t)
            width=max(width,extreme+span+cov*sd)
        end do
        where (valid) out%status=fd_bad_grid
        if (width>100) return
        if (requested_dt*max(0._dp,-r)>=.5_dp) return
        ! Same mesh as the scalar concentrated pricer for a one-strike
        ! strip; a geometric center of the valid strikes for wider strips.
        focus=.5_dp*(log(minval(k,mask=valid)/s)+log(maxval(k,mask=valid)/s))
        mid=n/2
        m=min(block_size,size(positions))
        allocate(logstock(0:n),grid(0:n),values(0:n,m),obstacle(0:n,m),policy(n-1,m), &
            down(n-1,m),up(n-1,m),coeff(n-1,6,2,m),rhs(n-1),work(n-1),solution(n-1),kn(m), &
            jump_index(0:n),w(0:n),post(0:n),stat=stat)
        if (stat/=0) return
        ok=.false.
        if (present(mesh_strikes)) then
            if (size(mesh_strikes)>0) then
                call multi_concentrated_log_grid(width,log(mesh_strikes/s),logstock,ok)
                if (.not. ok) return
            end if
        end if
        if (.not. ok) call concentrated_log_grid(width,focus,logstock)
        grid=x0*exp(logstock)
        hm=-logstock(mid-1)
        hp=logstock(mid+1)
        do beg=1,size(positions),block_size
            last=min(block_size,size(positions)-beg+1)
            ng=0
            do c=1,last
                idx=positions(beg+c-1)
                kn(c)=k(idx)/scale
                obstacle(:,c)=payoff_at(side(idx),grid,kn(c))
                values(:,c)=obstacle(:,c)
                out(idx)%status=qf_ok
                ! Volatilities are compared exactly: near values are not
                ! rounded together. A repeated volatility reuses a slot.
                do g=1,ng
                    if (group_vol(g)==vol(idx)) exit
                end do
                slot(c)=g
                if (g>ng) then
                    ng=g
                    group_vol(g)=vol(idx)
                    one_sided_group(g)=.false.
                    do i=1,n-1
                        call local_generator(logstock(i)-logstock(i-1),logstock(i+1)-logstock(i), &
                            vol(idx),r-q,down(i,g),up(i,g),fallback)
                        one_sided_group(g)=one_sided_group(g) .or. fallback
                    end do
                    max_rate(g)=maxval(down(:,g)+up(:,g)+max(0._dp,r))
                end if
                out(idx)%one_sided_drift=one_sided_group(g)
            end do
            start=0
            last_exercise=0
            do nevent=max(nd,nexercise),0,-1
                finish=t
                if (nevent>0) then
                    if (nexercise>0) then
                        finish=exercise_tau(nevent)
                    else
                        finish=cash_tau(nevent)
                    end if
                end if
                if (finish<=start) cycle
                steps=time_steps
                if (nd+nexercise>0) steps=max(1,ceiling((finish-start)/requested_dt))
                h=(finish-start)/steps
                do g=1,ng
                    theta(g)=.5_dp
                    if (h*max_rate(g)>2) theta(g)=min(1._dp,1-1/(h*max_rate(g)))
                    call assemble(r,down(:,g),up(:,g),h/2,1._dp,coeff(:,:,1,g))
                    if (scheme==fd_trbdf2) then
                        call assemble(r,down(:,g),up(:,g),tr_a*h,.5_dp,coeff(:,:,2,g))
                    else
                        call assemble(r,down(:,g),up(:,g),h,theta(g),coeff(:,:,2,g))
                    end if
                end do
                do j=1,steps+1
                    selector=2
                    if (j<=2) selector=1
                    if (j<=2) then
                        now=start+j*h/2
                    else
                        now=start+(j-1)*h
                    end if
                    if (j==steps+1) now=finish
                    do c=1,last
                        idx=positions(beg+c-1)
                        if (out(idx)%status/=qf_ok) cycle
                        if (nexercise>0) then
                            exercise_discount=exp(-r*(now-last_exercise))
                            left_bc=exercise_discount*obstacle(0,c)
                            right_bc=exercise_discount*obstacle(n,c)
                        else
                            left_bc=cash_boundary(side(idx),grid(0),kn(c),r,q,early,now, &
                                cash_tau(nevent+1:),amount(nevent+1:))
                            right_bc=cash_boundary(side(idx),grid(n),kn(c),r,q,early,now, &
                                cash_tau(nevent+1:),amount(nevent+1:))
                        end if
                        g=slot(c)
                        if (scheme==fd_trbdf2 .and. selector==2) then
                            intermediate=now-(1-tr_a)*h
                            if (nexercise>0) then
                                exercise_discount=exp(-r*(intermediate-last_exercise))
                                trleft=exercise_discount*obstacle(0,c)
                                trright=exercise_discount*obstacle(n,c)
                            else
                                trleft=cash_boundary(side(idx),grid(0),kn(c),r,q,early,intermediate, &
                                    cash_tau(nevent+1:),amount(nevent+1:))
                                trright=cash_boundary(side(idx),grid(n),kn(c),r,q,early,intermediate, &
                                    cash_tau(nevent+1:),amount(nevent+1:))
                            end if
                            post=values(:,c)
                            call prepared_step(coeff(:,:,2,g),early,trleft,trright,obstacle(:,c),values(:,c), &
                                rhs,work,solution,policy(:,c),.false.,it,ok)
                            if (ok) then
                                rhs=coeff(:,6,2,g)*(tr_b*values(1:n-1,c)+tr_c*post(1:n-1))
                                call solve_prepared(coeff(:,:,2,g),early,left_bc,right_bc,obstacle(:,c),values(:,c), &
                                    rhs,work,solution,policy(:,c),.false.,it2,ok)
                                it=max(it,it2)
                            end if
                        else
                            call prepared_step(coeff(:,:,selector,g),early,left_bc,right_bc,obstacle(:,c),values(:,c), &
                                rhs,work,solution,policy(:,c),j==1,it,ok)
                            if (selector==2 .and. theta(g)>.5_dp) out(idx)%extra_implicit=.true.
                        end if
                        if (.not. ok) out(idx)%status=fd_no_convergence
                        out(idx)%max_policy_iterations=max(out(idx)%max_policy_iterations,it)
                    end do
                end do
                if (nevent>0 .and. nexercise>0) then
                    do c=1,last
                        idx=positions(beg+c-1)
                        if (out(idx)%status==qf_ok) values(:,c)=max(values(:,c),obstacle(:,c))
                    end do
                    last_exercise=finish
                else if (nevent>0) then
                    call prepare_jump(grid,amount(nevent),jump_index,w)
                    do c=1,last
                        idx=positions(beg+c-1)
                        if (out(idx)%status/=qf_ok) cycle
                        zero_bc=payoff_at(side(idx),0._dp,kn(c)*exp(-r*finish))
                        if (early) zero_bc=max(zero_bc,payoff_at(side(idx),0._dp,kn(c)))
                        post=values(:,c)
                        do i=0,n
                            j=jump_index(i)
                            if (j<0) then
                                values(i,c)=(1-w(i))*zero_bc+w(i)*post(0)
                            else
                                values(i,c)=(1-w(i))*post(j)+w(i)*post(j+1)
                            end if
                        end do
                        if (early) values(:,c)=max(values(:,c),obstacle(:,c))
                    end do
                end if
                start=finish
            end do
            do c=1,last
                idx=positions(beg+c-1)
                if (out(idx)%status/=qf_ok) cycle
                dl=(values(mid,c)-values(mid-1,c))/hm
                dr=(values(mid+1,c)-values(mid,c))/hp
                d1=(hp*dl+hm*dr)/(hm+hp)
                d2=2*(dr-dl)/(hm+hp)
                out(idx)%price=scale*values(mid,c)
                out(idx)%delta=(scale/s)*d1
                out(idx)%gamma=((scale/s)/s)*(d2-d1)
            end do
        end do
    end function finite_difference_strip_rows

    pure subroutine assemble(r,down,up,dt,theta,a)
        real(dp), intent(in) :: r,down(:),up(:),dt,theta
        real(dp), intent(out) :: a(:,:)
        real(dp) :: inv,diag,b
        integer :: i
        b=(1-theta)*dt
        do i=1,size(down)
            diag=down(i)+up(i)+r
            inv=1/(1+theta*dt*diag)
            a(i,1)=-theta*dt*down(i)*inv
            a(i,2)=-theta*dt*up(i)*inv
            a(i,3)=b*down(i)*inv
            a(i,4)=(1-b*diag)*inv
            a(i,5)=b*up(i)*inv
            a(i,6)=inv
        end do
    end subroutine

    pure subroutine prepared_step(a,early,left,right,p,v,rhs,work,sol,policy,reset,iters,ok)
        real(dp), intent(in) :: a(:,:),left,right,p(0:)
        logical, intent(in) :: early,reset
        real(dp), intent(inout) :: v(0:)
        logical, intent(inout) :: policy(:)
        real(dp), intent(out) :: rhs(:),work(:),sol(:)
        logical, intent(out) :: ok
        integer, intent(out) :: iters
        integer :: i,n
        n=ubound(v,1)
        do i=1,n-1
            rhs(i)=a(i,3)*v(i-1)+a(i,4)*v(i)+a(i,5)*v(i+1)
        end do
        call solve_prepared(a,early,left,right,p,v,rhs,work,sol,policy,reset,iters,ok)
    end subroutine

    pure subroutine solve_prepared(a,early,left,right,p,v,rhs,work,sol,policy,reset,iters,ok)
        real(dp), intent(in) :: a(:,:),left,right,p(0:)
        logical, intent(in) :: early,reset
        real(dp), intent(inout) :: v(0:),rhs(:)
        logical, intent(inout) :: policy(:)
        real(dp), intent(out) :: work(:),sol(:)
        logical, intent(out) :: ok
        integer, intent(out) :: iters
        real(dp) :: residual,gap,err
        integer :: i,n
        n=ubound(v,1)
        v(0)=left
        v(n)=right
        rhs(1)=rhs(1)-a(1,1)*left
        rhs(n-1)=rhs(n-1)-a(n-1,2)*right
        if (.not. early) then
            policy=.false.
            call solve_variable_policy_tridiagonal(a(:,1),a(:,2),rhs,p(1:n-1),policy,sol,work,ok)
            if (ok) v(1:n-1)=sol
            iters=0
            return
        end if
        if (reset) then
            do i=1,n-1
                residual=v(i)-rhs(i)
                if (i>1) residual=residual+a(i,1)*v(i-1)
                if (i<n-1) residual=residual+a(i,2)*v(i+1)
                policy(i)=v(i)-p(i)<=residual
            end do
        end if
        do iters=1,n+2
            call solve_variable_policy_tridiagonal(a(:,1),a(:,2),rhs,p(1:n-1),policy,sol,work,ok)
            if (.not. ok) return
            v(1:n-1)=sol
            err=0
            do i=1,n-1
                residual=v(i)-rhs(i)
                if (i>1) residual=residual+a(i,1)*v(i-1)
                if (i<n-1) residual=residual+a(i,2)*v(i+1)
                gap=v(i)-p(i)
                policy(i)=gap<=residual
                err=max(err,abs(min(residual,gap))/max(1.e-10_dp,abs(v(i)),abs(rhs(i)),p(i)))
            end do
            if (err<=128*epsilon(err)) return
        end do
        ok=.false.
    end subroutine

    pure subroutine prepare_jump(grid,cash,index,w)
        real(dp), intent(in) :: grid(0:),cash
        integer, intent(out) :: index(0:)
        real(dp), intent(out) :: w(0:)
        real(dp) :: target
        integer :: i,j,n
        n=ubound(grid,1)
        j=0
        do i=0,n
            target=max(0._dp,grid(i)-cash)
            if (target<=grid(0)) then
                index(i)=-1
                w(i)=target/grid(0)
            else
                do while (j<n-1)
                    if (grid(j+1)>=target) exit
                    j=j+1
                end do
                index(i)=j
                w(i)=(target-grid(j))/(grid(j+1)-grid(j))
            end if
        end do
    end subroutine
end module qf_fd_strip
