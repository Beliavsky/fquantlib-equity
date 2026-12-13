module qf_fd_mesh
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp
    implicit none
    private
    public :: concentrated_log_grid, multi_concentrated_log_grid, local_generator
contains
    pure subroutine concentrated_log_grid(width,strike_log,x)
        real(dp), intent(in) :: width,strike_log
        real(dp), intent(out) :: x(0:)
        real(dp) :: focus,right_mass,left_mass,at_spot,floor_weight,softness
        real(dp) :: lo,hi,target,point,residual,grad,trial
        integer :: n,mid,i,j

        n = ubound(x,1)
        mid = n/2
        ! Nonzero background density plus two smooth peaks. Invert on
        ! each side of spot to keep S=spot exactly at the middle node.
        focus = strike_log/width
        softness = .1_dp
        floor_weight = .55_dp
        left_mass = mesh_mass(-1._dp,focus,softness,floor_weight)
        right_mass = mesh_mass(1._dp,focus,softness,floor_weight)
        at_spot = mesh_mass(0._dp,focus,softness,floor_weight)
        x(0) = -width
        x(mid) = 0
        x(n) = width
        do i = 1,n-1
            if (i == mid) cycle
            if (i < mid) then
                lo = -1
                hi = 0
                target = left_mass+(at_spot-left_mass)*i/mid
            else
                lo = 0
                hi = 1
                target = at_spot+(right_mass-at_spot)*(i-mid)/(n-mid)
            end if
            point = real(i-mid,dp)/mid
            do j = 1,50
                residual = mesh_mass(point,focus,softness,floor_weight)-target
                if (abs(residual) <= 8*epsilon(point)*max(1._dp,abs(target))) exit
                if (residual < 0) then
                    lo = point
                else
                    hi = point
                end if
                grad = floor_weight+.5_dp/sqrt(point**2+softness**2)+.5_dp/sqrt((point-focus)**2+softness**2)
                trial = point-residual/grad
                if (trial <= lo .or. trial >= hi) trial = (lo+hi)/2
                point = trial
            end do
            x(i) = width*point
        end do
    end subroutine concentrated_log_grid

    pure elemental real(dp) function mesh_mass(x,focus,softness,floor_weight) result(value)
        real(dp), intent(in) :: x,focus,softness,floor_weight
        value = floor_weight*x+.5_dp*asinh(x/softness)+.5_dp*asinh((x-focus)/softness)
    end function mesh_mass

    pure subroutine multi_concentrated_log_grid(width,strike_logs,x,ok,pin_spot)
        ! QuantLib 1.44 Concentrating1dMesher (multi-point density), evaluated
        ! by direct integration of its inverse ODE; see accompanying license.
        ! Spot is always a density center. The strip pins it at the midpoint.
        real(dp), intent(in) :: width,strike_logs(:)
        real(dp), intent(out) :: x(0:)
        logical, intent(out) :: ok
        logical, intent(in), optional :: pin_spot
        integer, parameter :: panels=128,max_strikes=16
        real(dp) :: centers(max_strikes+1),mass(0:panels),point,temp,target,lower,upper,f,guess
        integer :: n,mid,ncent,i,j,p,it
        logical :: pin

        ok=.false.
        x=0
        n=ubound(x,1)
        mid=n/2
        if (n<2 .or. size(strike_logs)>max_strikes) return
        if (.not. ieee_is_finite(width)) return
        if (width<=0 .or. width>100) return
        if (.not. all(ieee_is_finite(strike_logs))) return
        if (any(abs(strike_logs)>width)) return
        pin=.true.
        if (present(pin_spot)) pin=pin_spot
        centers(1)=0
        ncent=1
        do i=1,size(strike_logs)
            point=strike_logs(i)/width
            if (abs(point)<=32*epsilon(point)) cycle
            ncent=ncent+1
            centers(ncent)=point
        end do
        do i=2,ncent
            temp=centers(i)
            j=i-1
            do while (j>=1)
                if (centers(j)<=temp) exit
                centers(j+1)=centers(j)
                j=j-1
            end do
            centers(j+1)=temp
        end do
        j=1
        do i=2,ncent
            if (centers(i)-centers(j)<=32*epsilon(point)) cycle
            j=j+1
            centers(j)=centers(i)
        end do
        ncent=j
        mass(0)=0
        do p=1,panels
            mass(p)=mass(p-1)+density_integral(panel_edge(p-1),panel_edge(p),centers(:ncent))
        end do
        x(0)=-width
        x(n)=width
        p=1
        do i=1,n-1
            if (pin) then
                if (i==mid) then
                    x(i)=0
                    cycle
                else if (i<mid) then
                    target=mass(panels/2)*i/mid
                else
                    target=mass(panels/2)+(mass(panels)-mass(panels/2))*(i-mid)/(n-mid)
                end if
            else
                target=mass(panels)*i/n
            end if
            do while (mass(p)<target .and. p<panels)
                p=p+1
            end do
            lower=panel_edge(p-1)
            upper=panel_edge(p)
            point=lower+(upper-lower)*(target-mass(p-1))/(mass(p)-mass(p-1))
            do it=1,32
                f=mass(p-1)+density_integral(panel_edge(p-1),point,centers(:ncent))-target
                if (abs(f)<=8*epsilon(f)*mass(panels)) exit
                if (f>0) then
                    upper=point
                else
                    lower=point
                end if
                guess=point-f/mesh_density(point,centers(:ncent))
                if (guess<=lower .or. guess>=upper) guess=(lower+upper)/2
                point=guess
            end do
            if (it>32) return
            x(i)=width*point
        end do
        ok=all(x(1:n)>x(0:n-1))
    contains
        pure real(dp) function panel_edge(i) result(value)
            integer, intent(in) :: i
            value=-1._dp+2._dp*i/panels
        end function panel_edge
    end subroutine multi_concentrated_log_grid

    pure real(dp) function mesh_density(z,centers) result(value)
        real(dp), intent(in) :: z,centers(:)
        ! In normalized coordinates beta=(0.05*(end-start)/width)**2.
        value=sqrt(sum(1/(.1_dp**2+(z-centers)**2)))
    end function mesh_density

    pure real(dp) function density_integral(lo,hi,centers) result(value)
        real(dp), intent(in) :: lo,hi,centers(:)
        real(dp), parameter :: nodes(4)=[.1834346424956498_dp,.5255324099163290_dp, &
            .7966664774136267_dp,.9602898564975363_dp]
        real(dp), parameter :: weights(4)=[.3626837833783620_dp,.3137066458778873_dp, &
            .2223810344533745_dp,.1012285362903763_dp]
        real(dp) :: h,m
        integer :: i
        h=(hi-lo)/2
        m=(hi+lo)/2
        value=0
        do i=1,4
            value=value+weights(i)*(mesh_density(m-h*nodes(i),centers)+mesh_density(m+h*nodes(i),centers))
        end do
        value=value*h
    end function density_integral

    pure elemental subroutine local_generator(hm,hp,vol,carry,down,up,one_sided)
        real(dp), intent(in) :: hm,hp,vol,carry
        real(dp), intent(out) :: down,up
        logical, intent(out) :: one_sided
        real(dp) :: dm,dp_up,denom

        ! Match the risk-neutral stock drift and the infinitesimal second
        ! moment in log S. A constant has zero generator by construction.
        dm = 1-exp(-hm)
        dp_up = exp(hp)-1
        denom = hm**2*dp_up+hp**2*dm
        down = (vol**2*dp_up-carry*hp**2)/denom
        up = (vol**2*dm+carry*hm**2)/denom
        one_sided = min(down,up) < 0
        if (one_sided) then
            down = max(0._dp,-carry)/dm
            up = max(0._dp,carry)/dp_up
        end if
    end subroutine local_generator
end module qf_fd_mesh
