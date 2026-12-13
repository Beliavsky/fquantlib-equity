! Andersen QE-martingale step adapted from QuantLib v1.41 hestonprocess.cpp.
! Copyright (C) 2005, 2007, 2009, 2014 Klaus Spanderen
! See licenses/quantlib-heston-mc.txt.
module qf_heston_mc
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,black_price
    use qf_heston, only: heston_parameters,bates_jumps
    use qf_mc_random, only: counter_pair,mc_seed_limit
    use qf_bates_mc_jumps, only: jump_law,prepare_jumps,draw_log_jump
    use qf_discount, only: forward_path
    use qf_mc_curves, only: prepare_mc_curve,integrate_mc_curve
    use qf_payoff, only: payoff_at
    implicit none
    private
    integer, parameter, public :: qe_deterministic=0,qe_quadratic=1,qe_exponential=2,qe_zero_atom=3
    integer, parameter :: max_paths=2000000,max_steps=16384
    integer(int64), parameter :: event_budget=80000000_int64
    ! Reserve distinct jump domains; 0:4 are used by diffusion engines.
    integer(int64), parameter :: jump_count_domain=5_int64
    real(dp), parameter :: isqrt2=1/sqrt(2._dp)
    type, public :: heston_step_result
        real(dp) :: spot,variance
        integer :: branch,status
    end type heston_step_result
    type, public :: heston_mc_result
        real(dp) :: price,standard_error,ci_lower,ci_upper
        real(dp) :: normalized_spot_mean,normalized_spot_se,variance_mean,variance_se,variance_variance
        real(dp) :: mixed_mean,mixed_se
        integer :: paths,steps,quadratic_steps,exponential_steps,zero_atoms,positive_payoffs,status
    end type heston_mc_result
    type :: step_parameters
        real(dp) :: decay,one_minus,decay_average,theta_weight,dt,var_factor,mean_floor
        real(dp) :: a_mgf,k34,theta
        logical :: deterministic
    end type step_parameters
    public :: heston_qe_step,heston_european_mc,bates_european_mc
    ! Shared with the scheduled-exercise engine; market validation precedes setup.
    public :: step_parameters,setup,evolve,valid_model
contains
    pure elemental logical function valid_model(model) result(ok)
        type(heston_parameters), intent(in) :: model
        ok=.false.
        if (.not. all(ieee_is_finite([model%v0,model%kappa,model%theta,model%sigma,model%rho]))) return
        if (min(model%v0,model%kappa,model%theta,model%sigma)<0 .or. &
            max(model%v0,model%kappa,model%theta,model%sigma)>100._dp .or. abs(model%rho)>1._dp) return
        ok=.true.
    end function valid_model

    pure elemental function setup(dt,model) result(p)
        real(dp), intent(in) :: dt
        type(heston_parameters), intent(in) :: model
        type(step_parameters) :: p
        real(dp) :: x,half,k2
        x=model%kappa*dt
        p%decay=exp(-x)
        if (x<1.e-3_dp) then
            p%theta_weight=x*(.5_dp+x*(-1._dp/6+x*(1._dp/24+x*(-1._dp/120+x/720))))
            p%decay_average=1-p%theta_weight
            p%one_minus=x*p%decay_average
        else
            p%one_minus=1-p%decay
            p%decay_average=p%one_minus/x
            p%theta_weight=1-p%decay_average
        end if
        p%dt=dt
        p%theta=model%theta
        p%mean_floor=p%theta*p%one_minus
        p%var_factor=model%sigma**2*dt*p%decay_average
        p%deterministic=model%sigma==0._dp
        p%a_mgf=0._dp
        p%k34=0._dp
        if (p%deterministic) return
        ! Below this bound the volatility-of-variance roundoff is negligible
        ! at the supported numerical scales. Avoid overflowing 1/sigma.
        if (model%sigma<1.e-100_dp) then
            p%deterministic=.true.
            return
        end if
        half=.5_dp*dt
        p%k34=half*(1-model%rho)*(1+model%rho)
        k2=half*(model%kappa*model%rho/model%sigma-.5_dp)+model%rho/model%sigma
        p%a_mgf=k2+.5_dp*p%k34
    end function setup

    ! Compensated log(1+x), for x > -1 at working precision.
    pure elemental function log_one_plus(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y,u
        u=1+x
        if (u==1) then
            y=x
        else if (abs(x)<.5_dp) then
            y=log(u)*(x/(u-1))
        else
            y=log(u)
        end if
    end function log_one_plus

    ! Return log(S_new/S) less deterministic carry. The martingale
    ! correction follows the two upstream conditional MGFs, rearranged
    ! to avoid subtracting large terms in the small-sigma limit.
    pure elemental subroutine evolve(v,z_spot,z_var,p,vn,excess,branch,ok)
        real(dp), intent(in) :: v,z_spot,z_var
        type(step_parameters), intent(in) :: p
        real(dp), intent(out) :: vn,excess
        integer, intent(out) :: branch
        logical, intent(out) :: ok
        real(dp) :: m,s2,psi,a,root,noise,delta,inv_beta,w,tail,g,ivar,corr
        ok=.false.
        vn=0
        excess=0
        branch=qe_deterministic
        m=v*p%decay+p%mean_floor
        s2=p%var_factor*(v*p%decay+.5_dp*p%mean_floor)
        if (p%deterministic .or. s2==0._dp) then
            if (.not. p%deterministic .and. m==0._dp .and. v>0._dp) return
            vn=m
            ivar=p%dt*(v*p%decay_average+p%theta*p%theta_weight)
            excess=-.5_dp*ivar+sqrt(ivar)*z_spot
            ok=.true.
            return
        end if
        if (m<=0._dp) return
        ! Compare without forming the potentially very large s2/m**2.
        if (s2<1.5_dp*m*m) then
            branch=qe_quadratic
            psi=(s2/m)/m
            a=m*psi/(2*(1+sqrt(1-.5_dp*psi)))
            root=sqrt(m-a)
            noise=sqrt(a)*z_var
            vn=(root+noise)**2
            delta=noise*(2*root+noise)
            g=2*p%a_mgf*a
            if (g>=1) return
            corr=p%a_mgf*delta-(p%a_mgf*(m-a))*(g/(1-g))+.5_dp*log_one_plus(-g)
        else
            branch=qe_exponential
            inv_beta=.5_dp*(m+s2/m)
            w=m/inv_beta
            g=p%a_mgf*inv_beta
            if (g>=1) return
            tail=.5_dp*erfc(z_var*isqrt2)
            if (tail>=w) then
                branch=qe_zero_atom
                vn=0
            else
                vn=inv_beta*(log(w)-log(tail))
            end if
            corr=p%a_mgf*vn-log_one_plus(w*(g/(1-g)))
        end if
        ivar=p%k34*(v+vn)
        excess=corr-.5_dp*ivar+sqrt(ivar)*z_spot
        ok=ieee_is_finite(excess) .and. ieee_is_finite(vn)
    end subroutine evolve

    pure elemental function heston_qe_step(s,v,dt,r,q,model,z_spot,z_var) result(out)
        real(dp), intent(in) :: s,v,dt,r,q,z_spot,z_var
        type(heston_parameters), intent(in) :: model
        type(heston_step_result) :: out
        type(step_parameters) :: p
        real(dp) :: nan,vn,dx
        integer :: branch
        logical :: ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_step_result(nan,nan,qe_deterministic,qf_invalid)
        if (.not. valid_model(model) .or. .not. all(ieee_is_finite([s,v,dt,r,q,z_spot,z_var]))) return
        if (s<1.e-12_dp .or. s>1.e12_dp .or. v<0 .or. v>1.e6_dp .or. dt<0 .or. dt>100) return
        if (max(abs(r),abs(q))>1.e6_dp) return
        if (max(abs(r*dt),abs(q*dt))>30 .or. max(abs(z_spot),abs(z_var))>12) return
        if (dt==0) then
            out=heston_step_result(s,v,qe_deterministic,qf_ok)
            return
        end if
        p=setup(dt,model)
        call evolve(v,z_spot,z_var,p,vn,dx,branch,ok)
        out%status=qf_no_convergence
        if (.not. ok) return
        dx=log(s)+(r-q)*dt+dx
        if (abs(dx)>100) return
        out=heston_step_result(exp(dx),vn,branch,qf_ok)
    end function heston_qe_step

    pure elemental function heston_european_mc(side,s,k,t,r,q,model,paths,steps,seed,rate_path,yield_path) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(heston_parameters), intent(in) :: model
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(heston_mc_result) :: out
        out=european_mc(side,s,k,t,r,q,model,paths,steps,seed,rate_path=rate_path,yield_path=yield_path)
    end function heston_european_mc

    pure elemental function bates_european_mc(side,s,k,t,r,q,model,jumps,paths,steps,seed,rate_path,yield_path) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(heston_mc_result) :: out
        out=european_mc(side,s,k,t,r,q,model,paths,steps,seed,jumps,rate_path,yield_path)
    end function bates_european_mc

    pure elemental function european_mc(side,s,k,t,r,q,model,paths,steps,seed,jumps,rate_path,yield_path) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(heston_parameters), intent(in) :: model
        integer, intent(in), optional :: paths,steps,seed
        type(forward_path), intent(in), optional :: rate_path,yield_path
        type(heston_mc_result) :: out
        type(bates_jumps), intent(in), optional :: jumps
        type(forward_path), allocatable :: rates,yields
        real(dp) :: rate,yield,ri(1),qi(1)
        type(jump_law) :: law
        type(step_parameters) :: p
        integer :: n,ns,i,j,branch,quadratic,exponential,atoms,positive
        integer(int64) :: key,index
        real(dp) :: nan,df,forward,v,vn,x,dx,zs,zv,y,ivar,se(4),mean(4),m2(4),d(4),sample(4),price
        logical :: ok,has_jumps,exact_diffusion
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_mc_result(nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,0,0,0,0,0,0,qf_invalid)
        if (side/=qf_call .and. side/=qf_put) return
        if (.not. valid_model(model) .or. .not. all(ieee_is_finite([s,k,t,r,q]))) return
        if (min(s,k)<1.e-12_dp .or. max(s,k)>1.e12_dp .or. t<0 .or. t>100) return
        call prepare_mc_curve(rate_path,t,r,rates,rate,ok)
        if (.not. ok) return
        call prepare_mc_curve(yield_path,t,q,yields,yield,ok)
        if (.not. ok) return
        n=65536
        ns=64
        key=42
        if (present(paths)) n=paths
        if (present(steps)) ns=steps
        if (present(seed)) key=int(seed,int64)
        if (n<2 .or. n>max_paths .or. ns<1 .or. ns>max_steps .or. key<0 .or. key>=mc_seed_limit) return
        has_jumps=.false.
        if (present(jumps)) then
            call prepare_jumps(t,jumps,law,ok)
            if (.not. ok) return
            has_jumps=law%active
        end if
        if (allocated(rates) .or. allocated(yields)) then
            call integrate_mc_curve([t],rate,rates,ri)
            call integrate_mc_curve([t],yield,yields,qi)
            df=exp(-ri(1))
            forward=s*exp(ri(1)-qi(1))
        else
            df=exp(-rate*t)
            forward=s*exp((rate-yield)*t)
        end if
        p=setup(t,model)
        ivar=t*(model%v0*p%decay_average+model%theta*p%theta_weight)
        exact_diffusion=p%deterministic .or. ivar==0
        if (.not. has_jumps .and. (t==0 .or. exact_diffusion)) then
            out%status=qf_no_convergence
            price=black_price(side,forward,k,df,sqrt(ivar))
            if (.not. ieee_is_finite(price)) return
            vn=model%v0*p%decay+p%mean_floor
            out=heston_mc_result(price,0._dp,price,price,1._dp,0._dp,vn,0._dp,0._dp,vn,0._dp,0,0,0,0,0,0,qf_ok)
            return
        end if
        if (exact_diffusion) ns=1
        if (int(n,int64)*ns>event_budget) return
        p=setup(t/ns,model)
        index=0
        mean=0
        m2=0
        quadratic=0
        exponential=0
        atoms=0
        positive=0
        out%status=qf_no_convergence
        do i=1,n
            x=0
            v=model%v0
            do j=1,ns
                call counter_pair(index,2_int64,key,zs,zv)
                index=index+1
                call evolve(v,zs,zv,p,vn,dx,branch,ok)
                if (.not. ok .or. vn>1.e6_dp) return
                if (branch==qe_quadratic) quadratic=quadratic+1
                if (branch>=qe_exponential) exponential=exponential+1
                if (branch==qe_zero_atom) atoms=atoms+1
                x=x+dx
                if (abs(x)>100) return
                v=vn
            end do
            if (has_jumps) then
                call draw_log_jump(law,int(i-1,int64),jump_count_domain,key,dx,ok)
                if (.not. ok) return
                x=x+dx
                if (abs(x)>240) return
            end if
            y=exp(x)
            price=df*payoff_at(side,forward*y,k)
            if (price>0) positive=positive+1
            sample=[price,y,v,y*v]
            d=sample-mean
            mean=mean+d/real(i,dp)
            m2=m2+d*(sample-mean)
        end do
        se=sqrt(max(0._dp,m2)/real(n-1,dp)/real(n,dp))
        price=mean(1)
        out=heston_mc_result(price,se(1),max(0._dp,price-1.96_dp*se(1)),price+1.96_dp*se(1), &
            mean(2),se(2),mean(3),se(3),m2(3)/real(n-1,dp),mean(4),se(4),n,ns,quadratic,exponential,atoms,positive,qf_ok)
    end function european_mc
end module qf_heston_mc
