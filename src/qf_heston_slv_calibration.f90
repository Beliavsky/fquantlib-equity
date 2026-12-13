! Equal-count particle projection adapted from QuantLib 1.41.
! See licenses/quantlib-heston-slvmc.txt.
module qf_heston_slv_calibration
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface,valid_heston_leverage,make_heston_leverage,heston_leverage_value
    use qf_mc_random, only: counter_pair,mc_seed_limit
    implicit none
    private
    real(dp), parameter :: min_l=.01_dp,max_l=3._dp
    type, public :: slv_projection_result
        type(heston_leverage_surface) :: leverage
        real(dp), allocatable :: times(:),factors(:,:)
        integer :: status=qf_invalid, wing_knots=0, paths=0, steps=0
        real(dp) :: max_forward_relative_error=0
    end type
    type, public :: slv_particle_state
        real(dp) :: spot=0, variance=0
        integer :: status=qf_invalid
    end type
    type :: particle_coeff
        real(dp) :: decay, gap, average, eta2_gap, rho_eta_dt, rho_eta, perp, dt
        logical :: deterministic
    end type
    public :: project_heston_leverage, heston_slv_particle_step
contains
    pure elemental function valid_model(p) result(ok)
        type(heston_parameters), intent(in) :: p
        logical :: ok
        ok=.false.
        if (.not.all(ieee_is_finite([p%v0,p%kappa,p%theta,p%sigma,p%rho]))) return
        ok=p%v0>0 .and. p%v0<=2 .and. p%theta>=0 .and. p%theta<=2 .and. p%kappa>=0 .and. p%kappa<=20 &
           .and. p%sigma>=0 .and. p%sigma<=3 .and. abs(p%rho)<1
    end function

    pure elemental function prepare(p,dt) result(c)
        type(heston_parameters), intent(in) :: p
        real(dp), intent(in) :: dt
        type(particle_coeff) :: c
        real(dp) :: z
        z=p%kappa*dt
        c%decay=exp(-z)
        if (z<1.e-4_dp) then
            c%average=1-z*(.5_dp-z*(1._dp/6-z/24))
            c%gap=dt*c%average
        else
            c%gap=(1-c%decay)/p%kappa
            c%average=c%gap/dt
        end if
        c%eta2_gap=p%sigma**2*c%gap
        c%dt=dt
        c%perp=sqrt((1-p%rho)*(1+p%rho))
        c%deterministic=p%sigma<1.e-12_dp
        c%rho_eta=0
        c%rho_eta_dt=0
        if (.not.c%deterministic) then
            c%rho_eta=p%rho/p%sigma
            c%rho_eta_dt=c%rho_eta*p%kappa*dt
        end if
    end function

    pure elemental subroutine evolve(v,lev,zs,zv,p,c,vn,dx)
        real(dp), intent(in) :: v,lev,zs,zv
        type(heston_parameters), intent(in) :: p
        type(particle_coeff), intent(in) :: c
        real(dp), intent(out) :: vn,dx
        real(dp) :: m,s2,a,psi,tail,weight,invbeta,ivar,delta,noise,base,floor
        floor=p%kappa*c%gap*p%theta
        m=v*c%decay+floor
        s2=c%eta2_gap*(v*c%decay+floor/2)
        if (c%deterministic.or.s2==0) then
            vn=m
            ivar=c%dt*lev**2*(v*c%average+p%theta*(1-c%average))
            dx=-ivar/2+sqrt(ivar)*zs
        else
            if (s2<1.5_dp*m*m) then
                psi=(s2/m)/m
                a=m*psi/(2*(1+sqrt(1-psi/2)))
                base=sqrt(m-a)
                noise=sqrt(a)*zv
                vn=(base+noise)**2
                delta=(floor-v*p%kappa*c%gap)-a+noise*(2*base+noise)
            else
                tail=.5_dp*erfc(zv/sqrt(2._dp))
                invbeta=(m+s2/m)/2
                weight=m/invbeta
                vn=0
                if (tail<weight) vn=invbeta*(log(weight)-log(tail))
                delta=vn-v
            end if
            ivar=(v+vn)/2
            dx=-.5_dp*ivar*c%dt*lev**2+lev*(c%rho_eta*delta+c%rho_eta_dt*(ivar-p%theta)) &
               +lev*c%perp*sqrt(ivar*c%dt)*zs
        end if
    end subroutine

    pure elemental function heston_slv_particle_step(s,v,dt,r,q,p,lev,z_spot,z_variance) result(out)
        real(dp), intent(in) :: s,v,dt,r,q,lev,z_spot,z_variance
        type(heston_parameters), intent(in) :: p
        type(slv_particle_state) :: out
        type(particle_coeff) :: c
        real(dp) :: vn,dx
        if (.not.valid_model(p)) return
        if (.not.all(ieee_is_finite([s,v,dt,r,q,lev,z_spot,z_variance]))) return
        if (s<1.e-30_dp.or.s>1.e30_dp.or.v<0.or.v>100.or.abs(r)>2.or.abs(q)>2) return
        if (dt<1.e-8_dp.or.dt>1.or.lev<min_l.or.lev>max_l.or.max(abs(z_spot),abs(z_variance))>12) return
        c=prepare(p,dt)
        call evolve(v,lev,z_spot,z_variance,p,c,vn,dx)
        dx=log(s)+(r-q)*dt+dx
        out%status=qf_no_convergence
        if (.not.ieee_is_finite(dx).or..not.ieee_is_finite(vn)) return
        if (abs(dx)>100.or.vn>100) return
        out=slv_particle_state(exp(dx),vn,qf_ok)
    end function

    pure function project_heston_leverage(spot,t,r,q,p,target,knots,steps,paths,bins,seed,upstream_lag) result(out)
        real(dp), intent(in) :: spot,t,r,q,knots(:)
        type(heston_parameters), intent(in) :: p
        type(heston_leverage_surface), intent(in) :: target
        integer, intent(in) :: steps,paths,bins,seed
        logical, intent(in), optional :: upstream_lag
        type(slv_projection_result) :: out
        type(particle_coeff) :: c
        real(dp), allocatable :: s(:),v(:),zs(:),zv(:),srt(:),vrt(:),work_s(:),work_v(:),k(:),l(:)
        real(dp) :: dt,left,right,num_time,z,lev,dx,vn,avg,exact
        logical :: lag
        integer :: i,j,b,m,lo,hi,nk,start
        integer(int64) :: key,index
        if (.not.valid_model(p).or..not.valid_heston_leverage(target)) return
        if (.not.all(ieee_is_finite([spot,t,r,q])).or..not.all(ieee_is_finite(knots))) return
        if (spot<1.e-12_dp.or.spot>1.e12_dp.or.t<1.e-4_dp.or.t>10.or.abs(r)>1.or.abs(q)>1) return
        nk=size(knots)
        if (nk<1.or.nk>1000.or.steps<1.or.steps>512) return
        if (any(knots<spot/10).or.any(knots>10*spot).or.any(knots(2:)<=knots(:nk-1))) return
        if (paths<128.or.paths>262144.or.mod(paths,2)/=0.or.bins<2.or.bins>256.or.seed<0) return
        if (paths/bins<16.or.int(paths,int64)*steps>20000000_int64) return
        key=int(seed,int64)
        if (key>=mc_seed_limit) return
        lag=.false.
        if (present(upstream_lag)) lag=upstream_lag
        out%status=qf_no_convergence
        out%steps=steps
        out%paths=paths
        dt=t/steps
        c=prepare(p,dt)
        allocate(out%times(steps+1),out%factors(steps+1,nk))
        out%times=[(i*dt,i=0,steps)]
        out%factors(1,:)=heston_leverage_value(target,0._dp,knots)/sqrt(p%v0)
        if (lag) out%factors(1,:)=heston_leverage_value(target,0._dp,spot)/sqrt(p%v0)
        if (any(out%factors(1,:)<min_l).or.any(out%factors(1,:)>max_l)) return
        if (c%deterministic) then
            ! No Monte Carlo noise or division by a vanishing vol-of-vol.
            do j=1,steps
                right=out%times(j+1)
                num_time=right
                if (lag) num_time=out%times(j)
                z=p%theta+(p%v0-p%theta)*exp(-p%kappa*right)
                if (z<=tiny(z)) return
                out%factors(j+1,:)=heston_leverage_value(target,num_time,knots)/sqrt(z)
            end do
        else
            allocate(s(paths),v(paths),zs(paths),zv(paths),srt(paths),vrt(paths),work_s(paths),work_v(paths))
            allocate(k(bins),l(bins))
            s=spot
            v=p%v0
            index=0
            do j=1,steps
                left=out%times(j)
                right=out%times(j+1)
                num_time=right
                if (lag) num_time=left
                do i=1,paths/2
                    call counter_pair(index,33_int64,key,zs(i),zv(i))
                    index=index+1
                end do
                zs(paths/2+1:)=-zs(:paths/2)
                zv(paths/2+1:)=-zv(:paths/2)
                do i=1,paths
                    lev=linear(knots,out%factors(j,:),s(i))
                    call evolve(v(i),lev,zs(i),zv(i),p,c,vn,dx)
                    dx=log(s(i))+(r-q)*dt+dx
                    if (.not.ieee_is_finite(dx).or..not.ieee_is_finite(vn)) return
                    if (abs(dx)>90.or.vn>100) return
                    s(i)=exp(dx)
                    v(i)=vn
                end do
                exact=spot*exp((r-q)*right)
                out%max_forward_relative_error=max(out%max_forward_relative_error,abs(sum(s)/paths/exact-1))
                srt=s
                vrt=v
                call merge_sort(srt,vrt,work_s,work_v)
                lo=1
                do b=1,bins
                    m=paths/bins+merge(1,0,b<=mod(paths,bins))
                    hi=lo+m-1
                    avg=sum(vrt(lo:hi))/m
                    if (avg<1.e-12_dp) return
                    k(b)=.5_dp*(srt(lo)+srt(hi))
                    l(b)=heston_leverage_value(target,num_time,k(b))/sqrt(avg)
                    lo=hi+1
                end do
                ! Constant extension beyond the particle-bin centers is reported, not hidden.
                out%wing_knots=out%wing_knots+count(knots<k(1).or.knots>k(bins))
                start=1
                do i=1,bins
                    ! At very low variance adjacent bucket centers can coincide.
                    if (i>1) then
                        if (k(i)<=k(start-1)) cycle
                    end if
                    k(start)=k(i)
                    l(start)=l(i)
                    start=start+1
                end do
                do i=1,nk
                    out%factors(j+1,i)=linear(k(:start-1),l(:start-1),knots(i))
                end do
                if (any(out%factors(j+1,:)<min_l).or.any(out%factors(j+1,:)>max_l)) return
            end do
        end if
        ! No silent clipping of an unstable leverage fit.
        out%leverage=make_heston_leverage(out%times,knots,out%factors)
        if (valid_heston_leverage(out%leverage)) out%status=qf_ok
    end function

    pure function linear(knots,values,x) result(y)
        real(dp), intent(in) :: knots(:),values(:),x
        real(dp) :: y,w
        integer :: i,j,k
        i=1
        j=size(knots)
        if (x<=knots(i)) then
            y=values(i)
        else if (x>=knots(j)) then
            y=values(j)
        else
            do while(j-i>1)
                k=(i+j)/2
                if (x<knots(k)) then
                    j=k
                else
                    i=k
                end if
            end do
            w=(x-knots(i))/(knots(j)-knots(i))
            y=(1-w)*values(i)+w*values(j)
        end if
    end function

    pure subroutine merge_sort(s,v,ws,wv)
        real(dp), intent(inout) :: s(:),v(:)
        real(dp), intent(out) :: ws(:),wv(:)
        integer :: n,w,i,a,b,mid,hi,j,h
        logical :: take_left
        n=size(s)
        w=1
        do while (w<n)
            do i=1,n,2*w
                mid=min(n,i+w-1)
                hi=min(n,i+2*w-1)
                a=i
                b=mid+1
                do j=i,hi
                    if (a>mid) then
                        take_left=.false.
                    else if (b>hi) then
                        take_left=.true.
                    else
                        take_left=s(a)<=s(b)
                    end if
                    h=merge(a,b,take_left)
                    ws(j)=s(h)
                    wv(j)=v(h)
                    if (take_left) then
                        a=a+1
                    else
                        b=b+1
                    end if
                end do
            end do
            s=ws
            v=wv
            w=2*w
        end do
    end subroutine
end module qf_heston_slv_calibration
