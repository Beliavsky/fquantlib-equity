! Targeted port of QuantLib 1.41 HybridHestonHullWhiteProcess, BSMHullWhite
! branch (Klaus Spanderen, 2007, 2008), and HullWhiteForwardProcess
! (Banca Profilo S.p.A., 2006, 2007). See licenses/quantlib-hybrid-hw-path.txt.
module qf_hybrid_hw_path
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_heston_mc, only: valid_model
    use qf_bsm_hull_white, only: kernel_moments
    use qf_mc_random, only: counter_pair,counter_normal,mc_seed_limit
    implicit none
    private
    integer(int64), parameter :: pair_domain=24_int64,rate_domain=25_int64
    integer(int64), parameter :: max_events=100000000_int64
    type, public :: hybrid_hw_model
        type(heston_parameters) :: equity
        type(heston_hw_rate_parameters) :: rates
        real(dp) :: risk_free,dividend_yield,stock_rate_correlation,forward_time
    end type
    type, public :: hybrid_hw_state
        real(dp) :: spot,variance,short_rate,inverse_numeraire
        integer :: status
    end type
    type, public :: hybrid_hw_mc_result
        real(dp) :: price,standard_error,forward_spot_mean,forward_spot_se
        integer :: status
    end type
    type :: step_law
        real(dp) :: dt,sqrt_dt,decay,b,alpha0,mean_offset,spot_base,stock_shift
        real(dp) :: rate_sd,rate_cov,mean_b,second_b,rate_vol
        real(dp) :: remaining_b,log_num_const,alpha1
    end type
    public :: hybrid_hw_step,hybrid_hw_path,hybrid_hw_european_strip,hybrid_hw_snapshots
    public :: hybrid_hw_bond_ratio,hybrid_hw_bsm_grid_exact
contains
    pure elemental function hybrid_hw_step(spot,v,short_rate,now,dt,model,z0,z1,z2) result(out)
        real(dp), intent(in) :: spot,v,short_rate,now,dt,z0,z1,z2
        type(hybrid_hw_model), intent(in) :: model
        type(hybrid_hw_state) :: out
        type(step_law) :: p
        out=bad_state(qf_invalid)
        if (.not. valid(model)) return
        if (.not. all(ieee_is_finite([spot,v,short_rate,now,dt,z0,z1,z2]))) return
        if (spot<=0 .or. abs(v)>1.e6_dp .or. abs(short_rate)>100 .or. max(abs(z0),abs(z1),abs(z2))>40) return
        if (now<0 .or. dt<=0 .or. now>=model%forward_time) return
        if (dt>model%forward_time-now+16*epsilon(1._dp)*model%forward_time) return
        p=prepare(now,min(now+dt,model%forward_time),model)
        if (p%dt<=0) return
        out=advance(spot,v,short_rate,model,p,z0,z1,z2)
    end function

    pure subroutine hybrid_hw_path(spot,times,model,seed,path_index,out)
        ! Time grid includes time zero; last time can precede the numeraire date.
        real(dp), intent(in) :: spot,times(:)
        type(hybrid_hw_model), intent(in) :: model
        integer, intent(in) :: seed,path_index
        type(hybrid_hw_state), intent(out) :: out(:)
        type(step_law) :: p
        real(dp) :: z0,z1,z2
        integer :: i,n
        integer(int64) :: index,key
        out=bad_state(qf_invalid)
        n=size(times)
        key=int(seed,int64)
        if (n<2 .or. n>16385 .or. size(out)/=n .or. path_index<1 .or. key<0 .or. key>=mc_seed_limit) return
        if (int(path_index,int64)*(n-1)>mc_seed_limit .or. .not. valid(model)) return
        if (.not. ieee_is_finite(spot) .or. .not. all(ieee_is_finite(times))) return
        if (spot<1.e-12_dp .or. spot>1.e12_dp .or. times(1)/=0 .or. times(n)>model%forward_time) return
        if (any(times(2:)<=times(:n-1))) return
        out(1)=hybrid_hw_state(spot,model%equity%v0,model%risk_free,1._dp,qf_ok)
        do i=2,n
            p=prepare(times(i-1),times(i),model)
            index=int(path_index-1,int64)*(n-1)+i-2
            call normals(index,key,z0,z1,z2)
            out(i)=advance(out(i-1)%spot,out(i-1)%variance,out(i-1)%short_rate,model,p,z0,z1,z2)
            if (out(i)%status/=qf_ok) then
                out(i+1:)=bad_state(qf_no_convergence)
                return
            end if
        end do
    end subroutine

    pure subroutine hybrid_hw_snapshots(spot,times,keep,model,seed,offset,out,status,cash,pre_ex,exercise_spot, &
        cumulative_rate,cumulative_yield)
        ! Internal batched interface. Keep selected post-zero states, sharing
        ! the prepared step laws across paths. An offset separates RNG counters.
        real(dp), intent(in) :: spot,times(:)
        integer, intent(in) :: keep(:),seed,offset
        type(hybrid_hw_model), intent(in) :: model
        type(hybrid_hw_state), intent(out) :: out(:,:)
        integer, intent(out) :: status
        real(dp), intent(in), optional :: cash(:),cumulative_rate(:),cumulative_yield(:)
        logical, intent(in), optional :: pre_ex(:)
        real(dp), intent(out), optional :: exercise_spot(:,:)
        type(step_law), allocatable :: law(:)
        type(hybrid_hw_state) :: state
        integer :: paths,steps,i,j,k
        integer(int64) :: idx,key
        real(dp) :: z0,z1,z2,pre
        status=qf_invalid
        out=bad_state(qf_invalid)
        steps=size(times)-1
        paths=size(out,2)
        key=int(seed,int64)
        if (steps<1 .or. steps>16384 .or. paths<1 .or. offset<0 .or. key<0 .or. key>=mc_seed_limit) return
        if (int(paths,int64)*steps>max_events .or. (int(paths,int64)+offset)*steps>mc_seed_limit) return
        if (size(keep)<1 .or. size(keep)/=size(out,1)) return
        if (keep(1)<2 .or. keep(size(keep))>size(times) .or. any(keep(2:)<=keep(:size(keep)-1))) return
        if (.not. valid(model) .or. .not. ieee_is_finite(spot) .or. .not. all(ieee_is_finite(times))) return
        if (spot<1.e-12_dp .or. spot>1.e12_dp .or. times(1)/=0 .or. times(steps+1)>model%forward_time) return
        if (any(times(2:)<=times(:steps))) return
        if (present(cash)) then
            if (size(cash)/=steps .or. .not. all(ieee_is_finite(cash))) return
            if (any(cash<0)) return
        end if
        if (present(exercise_spot) .neqv. present(pre_ex)) return
        if (present(exercise_spot)) then
            if (any(shape(exercise_spot)/=shape(out)) .or. size(pre_ex)/=size(keep)) return
        end if
        if (present(cumulative_rate) .neqv. present(cumulative_yield)) return
        if (present(cumulative_rate)) then
            if (size(cumulative_rate)/=size(times) .or. size(cumulative_yield)/=size(times)) return
            if (.not. all(ieee_is_finite(cumulative_rate)) .or. .not. all(ieee_is_finite(cumulative_yield))) return
        end if
        allocate(law(steps))
        do j=1,steps
            law(j)=prepare(times(j),times(j+1),model)
            if (present(cumulative_rate)) then
                ! Keep the internal rate in the same reference coordinates
                ! as the flat process: actual instantaneous forwards may
                ! jump at curve pillars, but the OU factor does not.
                law(j)%spot_base=law(j)%spot_base-(model%risk_free-model%dividend_yield)*law(j)%dt &
                    +(cumulative_rate(j+1)-cumulative_rate(j))-(cumulative_yield(j+1)-cumulative_yield(j))
                law(j)%log_num_const=law(j)%log_num_const+model%risk_free*times(j+1)-cumulative_rate(j+1)
            end if
        end do
        status=qf_no_convergence
        do i=1,paths
            state=hybrid_hw_state(spot,model%equity%v0,model%risk_free,1._dp,qf_ok)
            k=1
            do j=1,steps
                idx=(int(i-1,int64)+offset)*steps+j-1
                call normals(idx,key,z0,z1,z2)
                state=advance(state%spot,state%variance,state%short_rate,model,law(j),z0,z1,z2)
                if (state%status/=qf_ok) return
                pre=state%spot
                if (present(cash)) state%spot=max(0._dp,pre-cash(j))
                if (j+1/=keep(k)) cycle
                if (present(exercise_spot)) exercise_spot(k,i)=merge(pre,state%spot,pre_ex(k))
                out(k,i)=state
                k=k+1
                if (k>size(keep)) exit
            end do
        end do
        status=qf_ok
    end subroutine

    pure subroutine hybrid_hw_european_strip(side,spot,strike,model,paths,steps,seed,out)
        integer, intent(in) :: side(:),paths,steps,seed
        real(dp), intent(in) :: spot,strike(:)
        type(hybrid_hw_model), intent(in) :: model
        type(hybrid_hw_mc_result), intent(out) :: out(:)
        type(step_law), allocatable :: law(:)
        type(hybrid_hw_state) :: state
        real(dp), allocatable :: mean(:),m2(:),y(:),delta(:)
        real(dp) :: z0,z1,z2,nan,dt,time0,time1,ms,vs,d,scale
        integer :: n,i,j
        integer(int64) :: index,key
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=hybrid_hw_mc_result(nan,nan,nan,nan,qf_invalid)
        n=size(side)
        key=int(seed,int64)
        if (n<1 .or. size(strike)/=n .or. size(out)/=n .or. .not. valid(model)) return
        if (any(side/=qf_call .and. side/=qf_put)) return
        if (.not. all(ieee_is_finite(strike)) .or. .not. ieee_is_finite(spot)) return
        if (min(spot,minval(strike))<1.e-12_dp .or. max(spot,maxval(strike))>1.e12_dp) return
        if (paths<2 .or. paths>2000000 .or. steps<1 .or. steps>16384 .or. key<0 .or. key>=mc_seed_limit) return
        if (int(paths,int64)*max(steps,n)>max_events) return
        allocate(law(steps),mean(n),m2(n),y(n),delta(n))
        dt=model%forward_time/steps
        do j=1,steps
            time0=(j-1)*dt
            time1=j*dt
            if (j==steps) time1=model%forward_time
            law(j)=prepare(time0,time1,model)
        end do
        mean=0
        m2=0
        ms=0
        vs=0
        out%status=qf_no_convergence
        do i=1,paths
            state=hybrid_hw_state(spot,model%equity%v0,model%risk_free,1._dp,qf_ok)
            do j=1,steps
                index=int(i-1,int64)*steps+j-1
                call normals(index,key,z0,z1,z2)
                state=advance(state%spot,state%variance,state%short_rate,model,law(j),z0,z1,z2)
                if (state%status/=qf_ok) return
            end do
            y=state%inverse_numeraire*max(0._dp,side*(state%spot-strike))
            delta=y-mean
            mean=mean+delta/i
            m2=m2+delta*(y-mean)
            d=state%spot-ms
            ms=ms+d/i
            vs=vs+d*(state%spot-ms)
        end do
        scale=1/(real(paths,dp)*(paths-1))
        out%price=mean
        out%standard_error=sqrt(max(0._dp,m2)*scale)
        out%forward_spot_mean=ms
        out%forward_spot_se=sqrt(max(0._dp,vs)*scale)
        out%status=qf_ok
    end subroutine

    pure elemental logical function valid(m) result(ok)
        type(hybrid_hw_model), intent(in) :: m
        ok=.false.
        if (.not. valid_model(m%equity)) return
        if (.not. all(ieee_is_finite([m%rates%mean_reversion,m%rates%rate_vol,m%risk_free, &
            m%dividend_yield,m%stock_rate_correlation,m%forward_time]))) return
        if (m%rates%mean_reversion<0 .or. m%rates%mean_reversion>25 .or. m%rates%rate_vol<0 .or. &
            m%rates%rate_vol>1 .or. max(abs(m%risk_free),abs(m%dividend_yield))>2) return
        if (m%forward_time<1.e-10_dp .or. m%forward_time>50 .or. abs(m%equity%rho)>=1 .or. &
            abs(m%stock_rate_correlation)>1) return
        if (m%equity%rho**2+m%stock_rate_correlation**2>1+4*epsilon(1._dp)) return
        ok=.true.
    end function

    pure elemental function b_kernel(a,h) result(b)
        real(dp), intent(in) :: a,h
        real(dp) :: b,x
        x=a*h
        if (x<1.e-4_dp) then
            b=h*(1-x*(.5_dp-x*(1._dp/6-x*(1._dp/24-x/120))))
        else
            b=(1-exp(-x))/a
        end if
    end function

    pure elemental function prepare(s,t,m) result(p)
        real(dp), intent(in) :: s,t
        type(hybrid_hw_model), intent(in) :: m
        type(step_law) :: p
        real(dp) :: a,eta,eta2,h,rem,es,et,eh,bs,bt,bh,br,m1,m2,j1,j2,shift
        a=m%rates%mean_reversion
        eta=m%rates%rate_vol
        eta2=eta**2
        h=t-s
        rem=m%forward_time-t
        es=exp(-a*s)
        et=exp(-a*t)
        eh=exp(-a*rem)
        bs=b_kernel(a,s)
        bt=b_kernel(a,t)
        bh=b_kernel(a,h)
        br=b_kernel(a,rem)
        call kernel_moments(a*h,m1,m2)
        j1=h*m1
        j2=h*h*m2
        p%dt=h
        p%sqrt_dt=sqrt(h)
        p%b=bh
        p%decay=exp(-a*h)
        p%alpha0=m%risk_free+.5_dp*eta2*bs*bs
        p%alpha1=m%risk_free+.5_dp*eta2*bt*bt
        p%mean_offset=p%alpha1-eta2*(br*bh+.5_dp*eh*bh*bh)
        p%stock_shift=eta*m%stock_rate_correlation*h*(br+eh*j1)
        p%spot_base=(m%risk_free-m%dividend_yield)*h &
            +eta2*h*(.5_dp*(bs*bs+2*bs*es*j1+es*es*j2)-(br*j1+eh*j2))
        p%rate_vol=eta
        p%rate_sd=eta*sqrt(.5_dp*b_kernel(a,2*h))
        p%rate_cov=.5_dp*eta2*bh*bh
        p%mean_b=eta*j1
        p%second_b=eta2*max(0._dp,j2-j1*j1)
        p%remaining_b=br
        call kernel_moments(a*rem,m1,m2)
        shift=rem*(bt*bt+2*bt*et*rem*m1-a*b_kernel(a,2*t)*rem*rem*m2)
        p%log_num_const=-m%risk_free*t+.5_dp*eta2*shift
    end function

    pure elemental subroutine hybrid_hw_bond_ratio(t,expiry,model,slope,constant)
        ! log(W_long(t)/W_expiry(t)) = constant + slope * internal short rate.
        ! Both weight laws share the same deterministic -R(0,t) and alpha(t).
        real(dp), intent(in) :: t,expiry
        type(hybrid_hw_model), intent(in) :: model
        real(dp), intent(out) :: slope,constant
        real(dp) :: a,eta2,bt,et,alpha,h1,h2,m1,m2,s1,s2
        a=model%rates%mean_reversion
        eta2=model%rates%rate_vol**2
        bt=b_kernel(a,t)
        et=exp(-a*t)
        alpha=model%risk_free+.5_dp*eta2*bt*bt
        h1=expiry-t
        h2=model%forward_time-t
        slope=exp(-a*h1)*b_kernel(a,h2-h1)
        call kernel_moments(a*h1,m1,m2)
        s1=h1*(bt*bt+2*bt*et*h1*m1-a*b_kernel(a,2*t)*h1*h1*m2)
        call kernel_moments(a*h2,m1,m2)
        s2=h2*(bt*bt+2*bt*et*h2*m1-a*b_kernel(a,2*t)*h2*h2*m2)
        constant=.5_dp*eta2*(s2-s1)-alpha*slope
    end subroutine hybrid_hw_bond_ratio

    pure logical function hybrid_hw_bsm_grid_exact(times,model) result(ok)
        ! The analytic European anchor matches only the unclipped joint
        ! Gaussian law on the actual simulation grid.
        real(dp), intent(in) :: times(:)
        type(hybrid_hw_model), intent(in) :: model
        type(step_law) :: law
        real(dp) :: vol,sd,cov,cap,rho
        integer :: j
        ok=.false.
        if (.not. valid(model)) return
        if (model%equity%sigma/=0) return
        if (model%equity%kappa/=0 .and. model%equity%v0/=model%equity%theta) return
        if (size(times)<2) return
        if (.not. all(ieee_is_finite(times))) return
        if (times(1)/=0 .or. times(size(times))>model%forward_time) return
        if (any(times(2:)<=times(:size(times)-1))) return
        if (model%rates%rate_vol/=0) then
            vol=sqrt(model%equity%v0)
            rho=model%stock_rate_correlation
            cap=terminal_cap(model%equity%rho)
            do j=2,size(times)
                law=prepare(times(j-1),times(j),model)
                call joint_stock_rate_noise(law,vol,rho,sd,cov)
                if (sd<=0 .or. law%rate_sd<=0) cycle
                if (abs((cov/sd)/law%rate_sd)>cap) return
            end do
        end if
        ok=.true.
    end function hybrid_hw_bsm_grid_exact

    pure elemental function terminal_cap(xi) result(cap)
        real(dp), intent(in) :: xi
        real(dp) :: cap
        cap=max(0._dp,sqrt((1-xi)*(1+xi))-sqrt(epsilon(1._dp)))
    end function terminal_cap

    pure elemental subroutine joint_stock_rate_noise(p,vol,rho,sd,cov)
        type(step_law), intent(in) :: p
        real(dp), intent(in) :: vol,rho
        real(dp), intent(out) :: sd,cov
        sd=p%sqrt_dt*sqrt((vol+rho*p%mean_b)**2+(1-rho*rho)*p%mean_b**2+p%second_b)
        cov=p%rate_cov
        ! The stock Brownian exposure covaries with the OU innovation
        ! through the same kernel integral in the step variance.
        cov=cov+p%rate_vol*vol*rho*p%b
    end subroutine joint_stock_rate_noise

    pure elemental function advance(spot,v,r,m,p,z0,z1,z2) result(out)
        real(dp), intent(in) :: spot,v,r,z0,z1,z2
        type(hybrid_hw_model), intent(in) :: m
        type(step_law), intent(in) :: p
        type(hybrid_hw_state) :: out
        real(dp) :: xi,rho,vv,vol,alpha,sd,cov,g,lr,ls,x,zr,vn,rr,ld
        out=bad_state(qf_no_convergence)
        xi=m%equity%rho
        rho=m%stock_rate_correlation
        vv=max(0._dp,v)
        vol=sqrt(vv)
        alpha=sqrt((1-xi)*(1+xi))
        call joint_stock_rate_noise(p,vol,rho,sd,cov)
        x=r-p%alpha0
        lr=p%spot_base+x*p%b-vol*p%stock_shift-.5_dp*vv*p%dt
        if (sd>0 .and. p%rate_sd>0) then
            ! Same terminal-correlation cap as QuantLib. Freeze v on the step.
            g=terminal_cap(xi)
            g=min(g,max(-g,(cov/sd)/p%rate_sd))
            zr=g*z0-(g/alpha)*xi*z1+sqrt(max(0._dp,1-(g/alpha)**2))*z2
        else
            zr=z2
        end if
        rr=p%mean_offset+p%decay*x+p%rate_sd*zr
        vn=v+m%equity%kappa*(m%equity%theta-vv)*p%dt &
            +m%equity%sigma*vol*p%sqrt_dt*(xi*z0+alpha*z1)
        ls=0
        if (spot>0) ls=log(spot)+lr+sd*z0
        ld=p%log_num_const+p%remaining_b*(rr-p%alpha1)
        if (.not. all(ieee_is_finite([ls,vn,rr,ld]))) return
        if (max(abs(ls),abs(ld))>90 .or. abs(vn)>1.e6_dp .or. abs(rr)>100) return
        out=hybrid_hw_state(exp(ls),vn,rr,exp(ld),qf_ok)
        if (spot==0) out%spot=0
    end function

    pure elemental subroutine normals(index,key,z0,z1,z2)
        integer(int64), intent(in) :: index,key
        real(dp), intent(out) :: z0,z1,z2
        call counter_pair(index,pair_domain,key,z0,z1)
        z2=counter_normal(index,rate_domain,key)
    end subroutine

    pure elemental function bad_state(status) result(out)
        integer, intent(in) :: status
        type(hybrid_hw_state) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=hybrid_hw_state(nan,nan,nan,nan,status)
    end function
end module qf_hybrid_hw_path
