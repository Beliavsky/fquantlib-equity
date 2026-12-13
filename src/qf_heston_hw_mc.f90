module qf_heston_hw_mc
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_expired,qf_no_convergence,black_price
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters,hw_deterministic_covariance
    use qf_heston_mc, only: step_parameters,setup,evolve,valid_model
    use qf_bsm_hull_white, only: kernel_moments
    use qf_mc_random, only: counter_normal,mc_seed_limit
    implicit none
    private
    integer(int64), parameter :: variance_domain=21_int64,event_budget=100000000_int64
    type, public :: heston_hw_mc_result
        real(dp) :: price,standard_error,paired_change,paired_error
        integer :: paths,steps,status
    end type heston_hw_mc_result
    public :: heston_hw_mc_strip
contains
    pure subroutine heston_hw_mc_strip(side,spot,strike,t,r,q,model,hw,rho_sr,paths,steps,seed,out)
        ! out(contract, correlation); correlation changes measured from rho_sr(1).
        integer, intent(in) :: side(:),paths,steps,seed
        real(dp), intent(in) :: spot,strike(:),t,r,q,rho_sr(:)
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        type(heston_hw_mc_result), intent(out) :: out(:,:)
        type(step_parameters) :: step,whole
        real(dp), allocatable :: loading(:),gap(:),mean(:,:),m2(:,:),paired(:,:),paired_m2(:,:),first(:)
        integer, allocatable :: otm(:)
        real(dp) :: nan,dt,df,f,fc,rate_w,rate_sd,alpha,ei,er,remaining,x,m1,m22
        real(dp) :: v,vn,z,iv,log_f,dx,s0,s1,joint,projection,rate_residual,w,y,dy,delta
        integer :: i,j,k,l,branch,nc,nr
        integer(int64) :: counter,key
        logical :: ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_hw_mc_result(nan,nan,nan,nan,0,0,qf_invalid)
        nc=size(strike)
        nr=size(rho_sr)
        if (nc<1 .or. nr<1 .or. size(side)/=nc .or. size(out,1)/=nc .or. size(out,2)/=nr) return
        if (any(side/=qf_call .and. side/=qf_put)) return
        if (.not. valid_model(model)) return
        if (.not. all(ieee_is_finite([spot,t,r,q,hw%mean_reversion,hw%rate_vol]))) return
        if (.not. all(ieee_is_finite(strike)) .or. .not. all(ieee_is_finite(rho_sr))) return
        if (t<0 .or. t>50 .or. max(abs(r),abs(q))>2) return
        if (min(spot,minval(strike))<1.e-12_dp .or. max(spot,maxval(strike))>1.e12_dp) return
        if (hw%mean_reversion<0 .or. hw%mean_reversion>25 .or. hw%rate_vol<0 .or. hw%rate_vol>1) return
        if (maxval(abs(rho_sr))>1) return
        alpha=(1-model%rho)*(1+model%rho)
        if (any(rho_sr**2>alpha+4*epsilon(1.0_dp))) return
        key=int(seed,int64)
        if (paths<2 .or. paths>2000000 .or. steps<1 .or. steps>16384 .or. key<0 .or. key>=mc_seed_limit) return
        if (int(paths,int64)*steps>event_budget .or. int(paths,int64)*nc*nr>event_budget) return
        if (t==0) then
            do k=1,nr
                out(:,k)%price=max(0._dp,side*(spot-strike))
            end do
            out%standard_error=0
            out%paired_change=0
            out%paired_error=0
            out%status=qf_expired
            return
        end if
        df=exp(-r*t)
        f=spot*exp((r-q)*t)
        out%status=qf_no_convergence
        dt=t/steps
        call kernel_moments(hw%mean_reversion*t,m1,m22)
        rate_w=t*(hw%rate_vol*t)**2*m22
        rate_sd=sqrt(rate_w)
        whole=setup(t,model)
        ei=t*(model%v0*whole%decay_average+model%theta*whole%theta_weight)
        if (whole%deterministic .or. ei==0) then
            er=hw%rate_vol*hw_deterministic_covariance(t,hw%mean_reversion,model)
            call project_rate(ei,er,rate_sd,projection,rate_residual)
            do k=1,nr
                w=combine_variance(ei,projection,rate_residual,1.0_dp,rho_sr(k))
                out(:,k)%price=black_price(side,f,strike,df,sqrt(w))
            end do
            if (.not. all(ieee_is_finite(out%price))) return
            do k=1,nr
                out(:,k)%paired_change=out(:,k)%price-out(:,1)%price
            end do
            out%standard_error=0
            out%paired_error=0
            out%status=qf_ok
            return
        end if
        step=setup(dt,model)
        call kernel_moments(hw%mean_reversion*dt,m1,m22)
        allocate(loading(steps))
        do j=1,steps
            remaining=(steps-j)*dt
            x=hw%mean_reversion*remaining
            ! Mean bond loading on the step, not a single point sample.
            loading(j)=hw%rate_vol*(bond_loading(hw%mean_reversion,remaining)+exp(-x)*dt*m1)
        end do
        allocate(otm(nc),gap(nc),mean(nc,nr),m2(nc,nr),paired(nc,nr),paired_m2(nc,nr),first(nc))
        otm=merge(qf_call,qf_put,f<=strike)
        gap=df*max(0._dp,side*(f-strike))
        mean=0
        m2=0
        paired=0
        paired_m2=0
        do i=1,paths
            v=model%v0
            s0=sqrt(v)
            iv=0
            joint=0
            log_f=0
            do j=1,steps
                counter=int(i-1,int64)*steps+j-1
                z=counter_normal(counter,variance_domain,key)
                ! Zero independent stock shock: QE-M returns the conditional
                ! log median, plus its exact discrete martingale adjustment.
                call evolve(v,0._dp,z,step,vn,dx,branch,ok)
                if (.not. ok) return
                s1=sqrt(vn)
                ei=.5_dp*dt*(v+vn)
                log_f=log_f+dx+.5_dp*alpha*ei
                iv=iv+ei
                joint=joint+loading(j)*(.5_dp*dt*(s0+s1))
                v=vn
                s0=s1
            end do
            if (.not. ieee_is_finite(log_f)) return
            if (abs(log_f)>200) return
            fc=f*exp(log_f)
            call project_rate(iv,joint,rate_sd,projection,rate_residual)
            do k=1,nr
                w=sqrt(combine_variance(iv,projection,rate_residual,alpha,rho_sr(k)))
                do l=1,nc
                    y=black_price(otm(l),fc,strike(l),df,w)
                    if (.not. ieee_is_finite(y)) return
                    if (k==1) first(l)=y
                    dy=y-first(l)
                    delta=y-mean(l,k)
                    mean(l,k)=mean(l,k)+delta/i
                    m2(l,k)=m2(l,k)+delta*(y-mean(l,k))
                    delta=dy-paired(l,k)
                    paired(l,k)=paired(l,k)+delta/i
                    paired_m2(l,k)=paired_m2(l,k)+delta*(dy-paired(l,k))
                end do
            end do
        end do
        do k=1,nr
            out(:,k)%price=mean(:,k)+gap
        end do
        out%standard_error=sqrt(max(0._dp,m2)/(real(paths,dp)*(paths-1)))
        out%paired_change=paired
        out%paired_error=sqrt(max(0._dp,paired_m2)/(real(paths,dp)*(paths-1)))
        out%paths=paths
        out%steps=steps
        out%status=qf_ok
    end subroutine heston_hw_mc_strip

    pure elemental function bond_loading(a,t) result(b)
        real(dp), intent(in) :: a,t
        real(dp) :: b,x
        x=a*t
        if (x<1.e-4_dp) then
            b=t*(1-x*(.5_dp-x*(1._dp/6-x*(1._dp/24-x/120))))
        else
            b=(1-exp(-x))/a
        end if
    end function bond_loading

    pure elemental subroutine project_rate(iv,joint,rate_sd,projection,residual)
        real(dp), intent(in) :: iv,joint,rate_sd
        real(dp), intent(out) :: projection,residual
        projection=0
        if (iv>0) projection=min(rate_sd,joint/sqrt(iv))
        residual=(rate_sd-projection)*(rate_sd+projection)
    end subroutine project_rate

    pure elemental function combine_variance(iv,projection,residual,alpha,rho) result(w)
        real(dp), intent(in) :: iv,projection,residual,alpha,rho
        real(dp) :: w
        w=(rho*sqrt(iv)+projection)**2+max(0._dp,alpha-rho*rho)*iv+residual
    end function combine_variance
end module qf_heston_hw_mc
