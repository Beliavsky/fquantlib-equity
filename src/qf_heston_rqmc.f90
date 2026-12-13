! Shared European strike-strip comparison under the existing Andersen QE-M step.
module qf_heston_rqmc
    use iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,black_price
    use qf_heston, only: heston_parameters
    use qf_heston_mc, only: step_parameters,setup,evolve,valid_model
    use qf_mc_random, only: counter_pair,mc_seed_limit
    use qf_sobol_bridge, only: sobol_plan,bridge_plan,make_sobol,sobol_reseed,sobol_gaussians,make_bridge,bridge_increments
    implicit none
    private
    integer, parameter, public :: heston_mc_philox=0,heston_mc_sobol=1,heston_mc_sobol_bridge=2
    type, public :: heston_rqmc_result
        real(dp) :: price,standard_error
        integer :: status
    end type
    public :: heston_mc_shared_strip
contains
    pure subroutine heston_mc_shared_strip(side,s,k,t,r,q,m,paths,steps,reps,seed,mode,out,replicate_prices)
        integer, intent(in) :: side(:),paths,steps,reps,mode
        integer(int64), intent(in) :: seed
        real(dp), intent(in) :: s,k(:),t,r,q
        type(heston_parameters), intent(in) :: m
        type(heston_rqmc_result), intent(out) :: out(size(k))
        real(dp), optional, intent(out) :: replicate_prices(:,:)
        type(step_parameters) :: p
        type(sobol_plan) :: plan
        type(bridge_plan) :: bridge
        real(dp), allocatable :: z(:),zs(:),zv(:)
        real(dp) :: nan,df,f,x,y,v,vn,a,b,dx,variance
        real(dp) :: total(size(k)),mean(size(k)),m2(size(k)),d(size(k)),sample(size(k))
        integer :: i,j,rep,st,branch
        integer(int64) :: key,id
        logical :: ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_rqmc_result(nan,nan,qf_invalid)
        if (present(replicate_prices)) then
            replicate_prices=nan
            if (size(replicate_prices,1)/=size(k) .or. size(replicate_prices,2)/=reps) return
        end if
        if (size(k)/=size(side) .or. size(k)<1 .or. size(k)>4096) return
        if (mode<heston_mc_philox .or. mode>heston_mc_sobol_bridge) return
        if (paths<2 .or. paths>1048576 .or. steps<1 .or. steps>256 .or. reps<2 .or. reps>256) return
        if (int(paths,int64)*steps*reps>134217728_int64) return
        if (seed<1 .or. seed>mc_seed_limit-reps) return
        if (mode/=heston_mc_philox .and. iand(paths,paths-1)/=0) return
        if (.not. all(ieee_is_finite([s,k,t,r,q])) .or. .not. valid_model(m)) return
        if (min(s,minval(k))<1.e-12_dp .or. max(s,maxval(k))>1.e12_dp .or. t<0 .or. t>100) return
        if (max(abs(r),abs(q))>1) return
        if (any(side/=qf_call .and. side/=qf_put)) return
        df=exp(-r*t)
        f=s*exp((r-q)*t)
        p=setup(t,m)
        variance=t*(m%v0*p%decay_average+m%theta*p%theta_weight)
        if (t==0 .or. p%deterministic .or. variance==0) then
            mean=black_price(side,f,k,df,sqrt(variance))
            if (.not. all(ieee_is_finite(mean))) return
            out%price=mean
            out%standard_error=0
            out%status=qf_ok
            if (present(replicate_prices)) replicate_prices=spread(mean,dim=2,ncopies=reps)
            return
        end if
        if (mode/=heston_mc_philox) then
            call make_sobol(plan,2*steps,seed,st)
            if (st/=qf_ok) return
            allocate(z(2*steps),zs(steps),zv(steps))
        end if
        if (mode==heston_mc_sobol_bridge) then
            call make_bridge(bridge,steps,st)
            if (st/=qf_ok) return
        end if
        p=setup(t/steps,m)
        mean=0
        m2=0
        out%status=qf_no_convergence
        do rep=1,reps
            key=seed+rep-1
            if (mode/=heston_mc_philox .and. rep>1) then
                call sobol_reseed(plan,key,st)
                if (st/=qf_ok) return
            end if
            total=0
            id=0
            do i=1,paths
                if (mode/=heston_mc_philox) then
                    call sobol_gaussians(plan,int(i-1,int64),z,st)
                    if (st/=qf_ok) return
                    if (mode==heston_mc_sobol_bridge) then
                        call bridge_increments(bridge,z(1::2),zs,st)
                        if (st/=qf_ok) return
                        call bridge_increments(bridge,z(2::2),zv,st)
                        if (st/=qf_ok) return
                    else
                        zs=z(1::2)
                        zv=z(2::2)
                    end if
                end if
                x=0
                v=m%v0
                do j=1,steps
                    if (mode==heston_mc_philox) then
                        call counter_pair(id,2_int64,key,a,b)
                        id=id+1
                    else
                        a=zs(j)
                        b=zv(j)
                    end if
                    call evolve(v,a,b,p,vn,dx,branch,ok)
                    if (.not. ok .or. vn>1.e6_dp) return
                    x=x+dx
                    if (abs(x)>100) return
                    v=vn
                end do
                y=f*exp(x)
                total=total+max(0._dp,side*(y-k))
            end do
            sample=(df/paths)*total
            d=sample-mean
            mean=mean+d/rep
            m2=m2+d*(sample-mean)
            if (present(replicate_prices)) replicate_prices(:,rep)=sample
        end do
        out%price=mean
        out%standard_error=sqrt(max(0._dp,m2)/((reps-1._dp)*reps))
        out%status=qf_ok
    end subroutine
end module qf_heston_rqmc
