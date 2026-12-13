! European GJR-GARCH Edgeworth approximation, adapted from QuantLib 1.41.
! Copyright (C) 2008 Yee Man Chan. See licenses/quantlib-gjr-garch.txt.
module qf_gjr_garch
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_call, qf_put
    implicit none
    private
    real(dp), parameter :: inv_sqrt2pi = 0.39894228040143267794_dp
    type, public :: gjr_garch_parameters
        real(dp) :: initial_variance, omega, alpha, beta, gamma, lambda
    end type
    type, public :: gjr_garch_moments
        real(dp) :: mean, variance, skewness, kurtosis
        integer :: status
    end type
    type, public :: gjr_garch_result
        real(dp) :: price
        integer :: status
        logical :: violates_bounds
    end type
    public :: gjr_garch_log_moments, gjr_garch_european, gjr_garch_strip
contains
    pure elemental function cdf(x) result(p)
        real(dp), intent(in) :: x
        real(dp) :: p
        p = 0.5_dp*erfc(-x/sqrt(2._dp))
    end function

    ! Approximate moments of the terminal log return *excluding carry*.
    pure elemental function gjr_garch_log_moments(steps, model) result(out)
        integer, intent(in) :: steps
        type(gjr_garch_parameters), intent(in) :: model
        type(gjr_garch_moments) :: out
        real(dp) :: h0,w,a,b,g,l,p,n,m1,m2,m3,v1,v2,z1,x1,nan
        real(dp) :: h1,h2,h3,h32,h52,hh,hh2,h2h,hzh,hzh2,hhl32,hzhl32,hj
        real(dp) :: sh,sh2,sh3,shh,shhh,shh2,sh2h,shzh,shzh2,sh32zh,shz3h,she2h
        real(dp) :: shzhh,shhzh,shzhzh,raw1,raw2,raw3,raw4,var,sd,st1,st2,st3,st4
        real(dp), allocatable :: ah(:), bh(:), ch(:), dh(:), eh(:), divdiff(:)
        real(dp), allocatable :: sum_a(:), sum_b(:), sum_b0(:)
        integer :: i,j,k,remaining
        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = gjr_garch_moments(nan,nan,nan,nan,qf_invalid)
        h0=model%initial_variance
        w=model%omega
        a=model%alpha
        b=model%beta
        g=model%gamma
        l=model%lambda
        if (steps < 0 .or. steps > 2520) return
        if (.not.all(ieee_is_finite([h0,w,a,b,g,l]))) return
        if (min(h0,w,a,b) < 0 .or. max(h0,w,a,b,abs(g)) > 1 .or. a+g < 0 .or. abs(l)>5) return
        if (steps <= 1) then
            var=0._dp
            if (steps==1) var=h0
            out=gjr_garch_moments(-0.5_dp*var,var,0._dp,3._dp,qf_ok)
            return
        end if
        p=cdf(l)
        n=inv_sqrt2pi*exp(-0.5_dp*l*l)
        m1 = b+(a+g*p)*(1+l*l)+g*l*n
        if (a==0 .and. g==0) then
            h1=h0
            var=0
            do i=1,steps
                var=var+h1
                h1=w+b*h1
            end do
            out=gjr_garch_moments(-0.5_dp*var,var,0._dp,3._dp,qf_ok)
            return
        end if
        if (h0==0 .and. w==0) then
            out=gjr_garch_moments(0._dp,0._dp,0._dp,3._dp,qf_ok)
            return
        end if
        m2 = b*b+a*a*(l**4+6*l*l+3)+(g*g+2*a*g)*(l**4*p+(l**3+5*l)*n+(6*l*l+3)*p) &
            +2*b*a*(1+l*l)+2*g*b*((1+l*l)*p+l*n)
        m3 = b**3+3*b*(g*g+2*a*g)*((l**3+5*l)*n+(3+l**4+6*l*l)*p) &
            +a**3*(15+l**6+15*l**4+45*l*l) &
            +((a+g)**3-a**3)*((l**5+14*l**3+33*l)*n+(15+15*l**4+45*l*l+l**6)*p) &
            +3*b*b*(a*(1+l*l)+g*(l*n+(1+l*l)*p))+3*b*a*a*(3+l**4+6*l*l)
        out%status=qf_no_convergence
        if (real(steps,dp)*log(max(1._dp,m1,m2,m3))>40._dp) return
        v1=-2*a*l-2*g*(n+l*p)
        v2=-4*a*a*(3*l+l**3)-(4*g*g+8*a*g)*((l*l+2)*n+(l**3+3*l)*p) &
            -4*b*(a*l+g*(n+l*p))
        z1=b+a*(3+l*l)+g*(l*n+(3+l*l)*p)
        x1=-6*a*l-2*g*(4*n+3*l*p)

        ! Polynomials for E[h(i+k)|h(i)] and E[h(i+k)^2|h(i)].
        ! Use recurrences instead of dividing differences of nearly equal powers.
        allocate(ah(0:steps),bh(0:steps),ch(0:steps),dh(0:steps),eh(0:steps),divdiff(0:steps))
        allocate(sum_a(0:steps),sum_b(0:steps),sum_b0(0:steps))
        ah(0)=0; bh(0)=1; ch(0)=0; dh(0)=0; eh(0)=1; divdiff(0)=0
        sum_a(0)=0; sum_b(0)=0; sum_b0(0)=0
        do k=1,steps
            ah(k)=ah(k-1)+bh(k-1)*w
            bh(k)=bh(k-1)*m1
            ch(k)=ch(k-1)+dh(k-1)*w+eh(k-1)*w*w
            dh(k)=dh(k-1)*m1+eh(k-1)*2*w*m1
            eh(k)=eh(k-1)*m2
            divdiff(k)=bh(k-1)+m2*divdiff(k-1)
            sum_a(k)=sum_a(k-1)+ah(k)
            sum_b(k)=sum_b(k-1)+bh(k)
            sum_b0(k)=sum_b0(k-1)+bh(k-1)
        end do

        sh=0; sh2=0; sh3=0; shh=0; shhh=0; shh2=0; sh2h=0
        shzh=0; shzh2=0; sh32zh=0; shz3h=0; she2h=0
        shzhh=0; shhzh=0; shzhzh=0
        h3=h0**3
        do i=0,steps-1
            h1=ah(i)+bh(i)*h0
            h2=ch(i)+dh(i)*h0+eh(i)*h0*h0
            sh=sh+h1
            sh2=sh2+h2
            sh3=sh3+h3
            if (h1>1.e-100_dp) then
                h32=.375_dp*h2/sqrt(h1)+.625_dp*h1*sqrt(h1)
                h52=1.875_dp*sqrt(h1)*h2-.875_dp*h1*h1*sqrt(h1)
            else
                h32=0; h52=0
            end if
            do j=1,steps-i-1
                hh=ah(j)*h1+bh(j)*h2
                hh2=ch(j)*h1+dh(j)*h2+eh(j)*h3
                h2h=ah(j)*h2+bh(j)*h3
                hzh=v1*bh(j-1)*h32
                hzh2=2*w*v1*divdiff(j)*h32+v2*eh(j-1)*h52
                hj=ah(i+j)+bh(i+j)*h0
                shh=shh+hh
                shh2=shh2+hh2
                sh2h=sh2h+h2h
                shzh=shzh+hzh
                shzh2=shzh2+hzh2
                sh32zh=sh32zh+v1*bh(j-1)*h52
                shz3h=shz3h+x1*bh(j-1)*h52
                she2h=she2h+ah(j)*h1+z1*bh(j-1)*h2
                remaining=steps-i-j-1
                ! The innermost QuantLib lag sum is linear in these precomputed sums.
                shhh=shhh+sum_a(remaining)*hh+sum_b(remaining)*hh2
                shzhh=shzhh+sum_a(remaining)*hzh+sum_b(remaining)*hzh2
                if (hj>1.e-100_dp) then
                    hhl32=.375_dp*hh2/sqrt(hj)+.75_dp*sqrt(hj)*hh-.125_dp*hj*sqrt(hj)*h1
                    hzhl32=.375_dp*hzh2/sqrt(hj)+.75_dp*sqrt(hj)*hzh
                    shhzh=shhzh+v1*sum_b0(remaining)*hhl32
                    shzhzh=shzhzh+v1*sum_b0(remaining)*hzhl32
                end if
            end do
            h3=w**3+3*w*w*m1*h1+3*w*m2*h2+m3*h3
        end do

        raw1=-0.5_dp*sh
        raw2=0.25_dp*(2*shh+sh2)+sh-shzh
        st1=6*shhh+3*shh2+3*sh2h+sh3
        st2=3*shzh
        st3=2*shhzh+2*shzhh+2*sh32zh+shzh2
        st4=she2h+shh+sh2+2*shzhzh
        raw3=st2-st1/8+3*st3/4-3*st4/2
        raw4=6*she2h+12*shzhzh+3*sh2+3*(shhh+shh2) &
            -2*(3*(shhzh+shzhh+sh32zh+shzh2)+shz3h)
        var=raw2-raw1*raw1
        if (var<1.e-90_dp .or. var>100._dp .or. abs(raw1)>100._dp) return
        sd=sqrt(var)
        out=gjr_garch_moments(raw1,var,(raw3-3*var*raw1-raw1**3)/(var*sd), &
            (raw4+6*raw1*raw1*raw2-3*raw1**4-4*raw1*raw3)/(var*var),qf_ok)
    end function

    pure elemental function gjr_garch_european(side,spot,strike,df,yield_df,steps,model) result(out)
        integer, intent(in) :: side,steps
        real(dp), intent(in) :: spot,strike,df,yield_df
        type(gjr_garch_parameters), intent(in) :: model
        type(gjr_garch_result) :: out
        out=price_from_moments(side,spot,strike,df,yield_df,gjr_garch_log_moments(steps,model))
    end function

    pure function gjr_garch_strip(side,spot,strike,df,yield_df,steps,model) result(out)
        integer, intent(in) :: side(:),steps
        real(dp), intent(in) :: spot,strike(:),df,yield_df
        type(gjr_garch_parameters), intent(in) :: model
        type(gjr_garch_result) :: out(size(strike))
        type(gjr_garch_moments) :: moments
        out=gjr_garch_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid,.false.)
        if (size(side)/=size(strike)) return
        moments=gjr_garch_log_moments(steps,model)
        out=price_from_moments(side,spot,strike,df,yield_df,moments)
    end function

    pure elemental function price_from_moments(side,spot,strike,df,yield_df,moments) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,df,yield_df
        type(gjr_garch_moments), intent(in) :: moments
        type(gjr_garch_result) :: out
        real(dp) :: s,k,var,sd,shift,d,p,base,c3,c4,adjust,lower,upper,tol
        out=gjr_garch_result(ieee_value(0._dp,ieee_quiet_nan),qf_invalid,.false.)
        if (side/=qf_call .and. side/=qf_put) return
        if (.not.all(ieee_is_finite([spot,strike,df,yield_df]))) return
        if (min(spot,strike,df,yield_df)<1.e-80_dp .or. max(spot,strike,df,yield_df)>1.e80_dp) return
        out%status=moments%status
        if (out%status/=qf_ok) return
        s=spot*yield_df
        k=strike*df
        var=moments%variance
        if (side==qf_call) then
            lower=max(s-k,0._dp)
            upper=s
        else
            lower=max(k-s,0._dp)
            upper=k
        end if
        if (var<1.e-90_dp) then
            out%price=lower
            return
        end if
        sd=sqrt(var)
        shift=moments%mean+var/2
        d=(log(s)-log(k)+var/2+shift)/sd
        p=inv_sqrt2pi*exp(-.5_dp*d*d)
        c3=sd*(2*sd-d)*p/6
        c4=sd*(d*d-1-3*sd*(d-sd))*p/24
        adjust=moments%skewness*c3+(moments%kurtosis-3)*c4
        base=s*exp(shift)
        if (s>k) then
            ! Express the OTM put with upper-tail normal CDFs, not call minus parity.
            out%price=k*cdf(sd-d)-s*cdf(-d)+base*adjust &
                +(base*(1+moments%skewness*sd**3/6-(moments%kurtosis-3)*var*var/24)-s)*cdf(d)
            if (side==qf_call) out%price=out%price+s-k
        else
            out%price=base*((1+moments%skewness*sd**3/6-(moments%kurtosis-3)*var*var/24)*cdf(d)+adjust) &
                -k*cdf(d-sd)
            if (side==qf_put) out%price=out%price+k-s
        end if
        tol=64*epsilon(1._dp)*max(s,k)
        out%violates_bounds=out%price<lower-tol .or. out%price>upper+tol
    end function
end module qf_gjr_garch
