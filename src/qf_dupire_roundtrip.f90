! Reproducible European validation fixture, not a fitted-market surface adapter.
module qf_dupire_roundtrip
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_dupire, only: dupire_result,dupire_from_strike_variance,dupire_from_derivatives
    use qf_fd, only: fd_result,local_vol_fd_price_with_context
    implicit none
    private
    real(dp), parameter :: s0=100,turn=.125_dp,prob=.9_dp,v1=.04_dp,v2=.36_dp,kmax=4.8_dp,tmax=1.25_dp
    real(dp), parameter :: first=turn+1.e-6_dp, is2=1/sqrt(2._dp),log_two=log(2._dp)
    real(dp), parameter :: expiries(*)=[.75_dp,1.25_dp], strikes(*)=[85._dp,105._dp,130._dp]
    integer, parameter :: nk=1200,nt=200
    real(dp), parameter :: dk=2*kmax/nk
    type, public :: dupire_roundtrip_row
        integer :: side
        real(dp) :: expiry,strike,reference,price(3)
    end type dupire_roundtrip_row
    type, public :: dupire_roundtrip_report
        type(dupire_roundtrip_row) :: rows(12)
        real(dp) :: max_error(3),max_parity_error(3),max_coefficient_gap,max_coarse_table_error
        integer :: status=qf_invalid
    end type dupire_roundtrip_report
    public :: dupire_mixture_roundtrip,mixture_discount,mixture_forward,mixture_european,mixture_exact_vol
contains
    pure function dupire_mixture_roundtrip() result(report)
        type(dupire_roundtrip_report) :: report
        integer, parameter :: grids(*)=[180,540,1080]
        real(dp), allocatable :: surface(:,:)
        real(dp) :: t,k,discount,prepaid,xk,pair(3),pc
        integer :: i,j,side,l,row
        type(dupire_result) :: query
        type(fd_result) :: value

        report%max_coefficient_gap=0
        report%max_error=0
        report%max_parity_error=0
        report%max_coarse_table_error=0
        allocate(surface(0:nk,0:nt))
        do j=0,nt
            t=first+(tmax-first)*real(j,dp)/nt
            do i=0,nk
                k=-kmax+i*dk
                query=dupire_from_strike_variance(mixture_implied_variance,mixture_forward,t, &
                    mixture_forward(t)*exp(k),turn,tmax+.05_dp,-5._dp,5._dp)
                if (query%status/=qf_ok) then
                    report%status=query%status
                    return
                end if
                surface(i,j)=query%volatility
                report%max_coefficient_gap=max(report%max_coefficient_gap,abs(query%volatility-mixture_exact_vol(t,k)))
            end do
        end do
        row=0
        do i=1,size(expiries)
            t=expiries(i)
            discount=mixture_discount(t)
            prepaid=discount*mixture_forward(t)
            do j=1,size(strikes)
                k=strikes(j)
                xk=k/mixture_forward(t)
                do side=qf_call,qf_put,-2
                    row=row+1
                    report%rows(row)%side=side
                    report%rows(row)%expiry=t
                    report%rows(row)%strike=k
                    report%rows(row)%reference=mixture_european(side,t,k)
                    do l=1,size(grids)
                        ! X=S/F(t) has zero drift. The normalized terminal payoff
                        ! uses K/F(T); discounted currency value is D(T)*F(T)*u.
                        value=local_vol_fd_price_with_context(side,1._dp,xk,t,0._dp,0._dp,coefficient,surface, &
                            .40_dp,grids(l),grids(l), &
                            american=.false.,concentrated=.true.)
                        if (value%status/=qf_ok) then
                            report%status=value%status
                            return
                        end if
                        pc=prepaid*value%price
                        report%rows(row)%price(l)=pc
                        report%max_error(l)=max(report%max_error(l),abs(pc-report%rows(row)%reference))
                    end do
                    ! Hold the PDE fixed at the finest grid and thin only the
                    ! strike axis of the coefficient table by a factor of three.
                    value=local_vol_fd_price_with_context(side,1._dp,xk,t,0._dp,0._dp,coefficient,surface(::3,:), &
                        .40_dp,grids(3),grids(3),american=.false.,concentrated=.true.)
                    if (value%status/=qf_ok) then
                        report%status=value%status
                        return
                    end if
                    report%max_coarse_table_error=max(report%max_coarse_table_error, &
                        abs(prepaid*value%price-report%rows(row)%reference))
                    if (side==qf_call) then
                        pair=report%rows(row)%price
                    else
                        report%max_parity_error=max(report%max_parity_error,abs(pair-report%rows(row)%price-(prepaid-discount*k)))
                    end if
                end do
            end do
        end do
        report%status=qf_ok
    end function dupire_mixture_roundtrip

    pure real(dp) function coefficient(time,spot,surface) result(vol)
        real(dp), intent(in) :: time,spot,surface(0:,0:)
        type(dupire_result) :: initial
        real(dp) :: u,v,aa,bb,m
        integer :: a,b,nx,ny
        vol=ieee_value(0._dp,ieee_quiet_nan)
        m=log(spot)
        if (abs(m)>kmax .or. time<0 .or. time>tmax) return
        if (time<=turn) then
            ! The input implied surface is exactly flat in k in this segment.
            initial=dupire_from_derivatives(m,v1*time,v1,0._dp,0._dp)
            if (initial%status==qf_ok) vol=initial%volatility
            return
        end if
        if (time<first) return
        nx=ubound(surface,1)
        ny=ubound(surface,2)
        u=nx*(m+kmax)/(2*kmax)
        v=ny*(time-first)/(tmax-first)
        a=min(nx-1,int(u))
        b=min(ny-1,int(v))
        aa=u-a
        bb=v-b
        vol=(1-bb)*((1-aa)*surface(a,b)+aa*surface(a+1,b)) + bb*((1-aa)*surface(a,b+1)+aa*surface(a+1,b+1))
    end function coefficient

    pure real(dp) function mixture_forward(t) result(f)
        real(dp), intent(in) :: t
        f=s0*exp(.04_dp*t+.025_dp*t*t)
    end function mixture_forward

    pure elemental real(dp) function mixture_discount(t) result(d)
        real(dp), intent(in) :: t
        d=exp(-.055_dp*t-.02_dp*t*t)
    end function mixture_discount

    pure real(dp) function mixture_european(side,t,k) result(price)
        integer, intent(in) :: side
        real(dp), intent(in) :: t,k
        real(dp) :: f,d,w1,w2
        f=mixture_forward(t)
        d=mixture_discount(t)
        call components(t,w1,w2)
        price=prob*black_price(side,f,k,d,sqrt(w1))+(1-prob)*black_price(side,f,k,d,sqrt(w2))
    end function mixture_european

    pure elemental subroutine components(t,w1,w2)
        real(dp), intent(in) :: t
        real(dp), intent(out) :: w1,w2
        w1=v1*t
        w2=v1*min(t,turn)+v2*max(0._dp,t-turn)
    end subroutine components

    pure elemental real(dp) function mixture_exact_vol(t,k) result(vol)
        ! Independent density-weighted answer used only to validate the table.
        real(dp), intent(in) :: t,k
        real(dp) :: w1,w2,z1,z2,ratio
        vol=sqrt(v1)
        if (t<=turn) return
        call components(t,w1,w2)
        z1=log(prob)-.5_dp*(log(w1)+(k+w1/2)**2/w1)
        z2=log(1-prob)-.5_dp*(log(w2)+(k+w2/2)**2/w2)
        if (z2>=z1) then
            ratio=exp(z1-z2)
            vol=sqrt((v2+v1*ratio)/(1+ratio))
        else
            ratio=exp(z2-z1)
            vol=sqrt((v1+v2*ratio)/(1+ratio))
        end if
    end function mixture_exact_vol

    pure real(dp) function mixture_implied_variance(t,strike) result(w)
        ! Invert the mixture OTM premium in log space, even when the
        ! ordinary floating-point premium underflows at a PDE wing.
        real(dp), intent(in) :: t,strike
        real(dp) :: m,lo,hi,a,b,g,target
        integer :: n

        call components(t,lo,hi)
        if (lo==hi) then
            w=lo
            return
        end if
        m=abs(log(strike/mixture_forward(t)))
        a=log(prob)+log_black_otm(m,lo)
        b=log(1-prob)+log_black_otm(m,hi)
        g=max(a,b)
        target=g+log(1+exp(min(a,b)-g))
        do n=1,44
            w=(lo+hi)/2
            if (log_black_otm(m,w)<target) then
                lo=w
            else
                hi=w
            end if
        end do
        w=(lo+hi)/2
    end function mixture_implied_variance

    pure elemental real(dp) function log_black_otm(m,w) result(p)
        ! Premium / min(forward,strike). The exp(m) in the second Black
        ! term cancels the normal exponents analytically, not numerically.
        real(dp), intent(in) :: m,w
        real(dp) :: root,x,y,a,b,d
        root=sqrt(w)
        x=(m/root-root/2)*is2
        y=(m/root+root/2)*is2
        a=log(erfc_scaled(x))
        b=log(erfc_scaled(y))
        d=a-b
        p=-x*x-log_two+a+log(2*sinh(d/2))-d/2
    end function log_black_otm
end module qf_dupire_roundtrip
