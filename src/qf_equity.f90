module qf_equity
    use iso_fortran_env, only: real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_brent, only: brent
    implicit none
    private
    integer, parameter, public :: dp = real64, qf_call = 1, qf_put = -1
    integer, parameter, public :: qf_ok = 0, qf_invalid = 1, qf_outside_bounds = 2, qf_at_lower = 3, &
        qf_at_upper = 4, qf_ill_conditioned = 5, qf_no_convergence = 6, qf_expired = 7
    real(dp), parameter :: pi = acos(-1.0_dp), is2 = 1.0_dp/sqrt(2.0_dp), iphi = 1.0_dp/sqrt(2.0_dp*pi)
    real(dp), parameter :: max_stddev = 32.0_dp
    type, public :: bsm_result
        real(dp) :: price, delta, gamma, vega, theta, rho
        integer :: status
    end type bsm_result
    type, public :: iv_result
        real(dp) :: vol, price_error, vol_uncertainty
        integer :: status
    end type iv_result
    type, public :: lirs_iv_result
        type(iv_result) :: iv
        integer :: iterations
        logical :: used_brent
    end type lirs_iv_result
    public :: bsm_implied_vol_lirs
    public :: normal_quantile
    public :: black_price, bsm_price_greeks, bsm_implied_vol, bsm_chain, status_name
contains
    pure elemental function cdf(x) result(y)
        real(dp), intent(in) :: x
        real(dp) :: y
        y = 0.5_dp*erfc(-x*is2)
    end function cdf

    pure elemental function bounded_positive(x) result(valid)
        real(dp), intent(in) :: x
        logical :: valid
        valid = .false.
        if (.not. ieee_is_finite(x)) return
        valid = x >= 1.0e-100_dp .and. x <= 1.0e100_dp
    end function bounded_positive

    pure elemental function log_ratio(hi, lo) result(m)
        real(dp), intent(in) :: hi, lo
        real(dp) :: m, p
        p = (hi-lo)/hi
        if (p < 1.0e-4_dp) then
            m = p*(1+p*(0.5_dp+p*(1.0_dp/3+p*0.25_dp)))
        else
            m = log(hi/lo)
        end if
    end function log_ratio

    ! Black time value divided by discount*min(forward,strike), independent of call/put.
    pure elemental function otm_ratio(m,w) result(p)
        real(dp), intent(in) :: m,w
        real(dp) :: p,z,a,b,diff
        p = 0
        if (w <= 0) return
        if (m == 0) then
            p = erf(0.5_dp*w*is2)
            return
        end if
        if (m > w*(40+0.5_dp*w)) return
        z = -m/w
        a = z+w/2
        b = z-w/2
        if (w <= 1.0e-5_dp) then
            ! Midpoint approximation to the difference of two scaled tails.
            diff = w*(2*iphi + z*erfc_scaled(-z*is2))
            p = 0.5_dp*exp(-0.5_dp*a*a)*diff
        else if (a < 4) then
            diff = erfc_scaled(-a*is2)-erfc_scaled(-b*is2)
            p = 0.5_dp*exp(-0.5_dp*a*a)*diff
        else
            p = cdf(a)-0.5_dp*exp(-0.5_dp*a*a)*erfc_scaled(-b*is2)
        end if
        p = min(1.0_dp,max(0.0_dp,p))
    end function otm_ratio

    ! NaN on an invalid input; zero total standard deviation is allowed.
    pure elemental function black_price(side,forward,strike,discount,stddev) result(price)
        integer, intent(in) :: side
        real(dp), intent(in) :: forward,strike,discount,stddev
        real(dp) :: price,lo,m
        price = ieee_value(0.0_dp,ieee_quiet_nan)
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. (bounded_positive(forward) .and. bounded_positive(strike) .and. bounded_positive(discount))) return
        if (.not. ieee_is_finite(stddev)) return
        if (stddev < 0 .or. stddev > max_stddev) return
        lo = min(forward,strike)
        m = log_ratio(max(forward,strike),lo)
        price = discount*(max(0.0_dp,side*(forward-strike))+lo*otm_ratio(m,stddev))
    end function black_price

    pure elemental subroutine market(side,s,k,t,r,q,f,d,ok)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        real(dp), intent(out) :: f,d
        logical, intent(out) :: ok
        ok = .false.
        f = 0
        d = 0
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. (bounded_positive(s) .and. bounded_positive(k))) return
        if (.not. all(ieee_is_finite([t,r,q]))) return
        if (t < 0 .or. t > 1.0e6_dp .or. abs(r) > 1.0e6_dp .or. abs(q) > 1.0e6_dp) return
        if (t > 0 .and. t < 1.0e-16_dp) return
        if (abs(r*t) > 100 .or. abs(q*t) > 100 .or. abs((r-q)*t) > 100) return
        d = exp(-r*t)
        f = s*exp((r-q)*t)
        ok = bounded_positive(f)
    end subroutine market

    pure elemental function bsm_price_greeks(side,s,k,t,r,q,vol) result(g)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,vol
        type(bsm_result) :: g
        real(dp) :: f,d,w,d1,d2,m,logfk,n1,n2,density,carry,sqrt_t,nan
        logical :: ok
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        g = bsm_result(nan,nan,nan,nan,nan,nan,qf_invalid)
        call market(side,s,k,t,r,q,f,d,ok)
        if (.not. ok .or. .not. ieee_is_finite(vol)) return
        if (vol < 0 .or. vol > 1.0e12_dp) return
        sqrt_t = sqrt(t)
        w = vol*sqrt_t
        if (w > max_stddev) return
        g%price = black_price(side,f,k,d,w)
        g%status = qf_ok
        ! At the deterministic boundary this API returns price only.
        if (w < 1.0e-100_dp) return
        m = log_ratio(max(f,k),min(f,k))
        logfk = sign(m,f-k)
        ! Clip only where the normal density is below double precision range.
        if (m > 60*w) then
            d1 = sign(60.0_dp,logfk)
        else
            d1 = logfk/w + w/2
        end if
        d2 = d1-w
        n1 = cdf(side*d1)
        n2 = cdf(side*d2)
        density = iphi*exp(-d1*d1/2)
        carry = exp(-q*t)
        g%delta = side*carry*n1
        g%gamma = carry*density/(s*w)
        g%vega = s*carry*density*sqrt_t
        g%theta = -(s*carry*density*vol)/(2*sqrt_t) + side*(q*s*carry*n1-r*k*d*n2)
        g%rho = side*k*d*t*n2
    end function bsm_price_greeks

    pure function iv_objective(x,context) result(y)
        real(dp), intent(in) :: x,context(:)
        real(dp) :: y,p
        p = otm_ratio(context(1),exp(x))
        y = -1500-context(2)
        if (p > 0) y = log(p)-context(2)
    end function iv_objective

    pure elemental function bsm_implied_vol(side,s,k,t,r,q,quote,quote_tol) result(iv)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,quote
        real(dp), intent(in), optional :: quote_tol
        type(iv_result) :: iv
        integer :: iterations
        logical :: fallback
        call invert_bsm(side,s,k,t,r,q,quote,quote_tol,.false.,iv,iterations,fallback)
    end function bsm_implied_vol

    pure elemental function bsm_implied_vol_lirs(side,s,k,t,r,q,quote,quote_tol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,quote
        real(dp), intent(in), optional :: quote_tol
        type(lirs_iv_result) :: out
        call invert_bsm(side,s,k,t,r,q,quote,quote_tol,.true.,out%iv,out%iterations,out%used_brent)
    end function bsm_implied_vol_lirs

    pure subroutine invert_bsm(side,s,k,t,r,q,quote,quote_tol,use_lirs,iv,iterations,fallback)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,quote
        real(dp), intent(in), optional :: quote_tol
        logical, intent(in) :: use_lirs
        type(iv_result), intent(out) :: iv
        integer, intent(out) :: iterations
        logical, intent(out) :: fallback
        type(bsm_result) :: g
        real(dp) :: f,d,lower,upper,scale,m,target,x,left,right,fl,fr,tol,nan
        logical :: ok
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        iterations=0
        fallback=.false.
        iv = iv_result(nan,nan,nan,qf_invalid)
        call market(side,s,k,t,r,q,f,d,ok)
        if (.not. ok .or. .not. ieee_is_finite(quote)) return
        if (present(quote_tol)) then
            if (.not. ieee_is_finite(quote_tol)) return
            if (quote_tol < 0 .or. quote_tol > 1.0e200_dp) return
        end if
        lower = d*max(0.0_dp,side*(f-k))
        upper = d*merge(f,k,side == qf_call)
        iv%status = qf_outside_bounds
        if (quote < lower .or. quote > upper) return
        if (t == 0) then
            if (quote == lower) iv%status = qf_expired
            return
        end if
        if (upper <= lower) then
            iv%status = qf_ill_conditioned
            return
        end if
        if (quote == lower) then
            iv = iv_result(0.0_dp,0.0_dp,nan,qf_at_lower)
            return
        end if
        if (quote == upper) then
            iv%status = qf_at_upper
            return
        end if
        scale = d*min(f,k)
        target = (quote-lower)/scale
        if (target <= 0 .or. target >= 1) then
            iv%status = qf_ill_conditioned
            return
        end if
        m = log_ratio(max(f,k),min(f,k))
        ok=.false.
        if (use_lirs) call lirs_stddev(m,target,x,iterations,ok)
        if (ok) then
            iv%vol=x/sqrt(t)
        else
            fallback=use_lirs
            target = log(target)
            left = log(tiny(1.0_dp))
            right = log(max_stddev)
            fl = iv_objective(left,[m,target])
            fr = iv_objective(right,[m,target])
            iv%status = qf_no_convergence
            if (fl > 0 .or. fr < 0) return
            call brent(iv_objective,[m,target],left,right,fl,fr,x,ok)
            if (.not. ok) return
            iv%vol = exp(x)/sqrt(t)
        end if
        g = bsm_price_greeks(side,s,k,t,r,q,iv%vol)
        iv%price_error = g%price-quote
        tol = 1.0e-12_dp*max(d*f,d*k)
        if (present(quote_tol)) tol = quote_tol
        tol = max(tol,8*epsilon(tol)*quote)
        iv%status = qf_ill_conditioned
        if (.not. ieee_is_finite(g%vega)) return
        if (g%vega <= tiny(tol)) return
        ! Avoid overflowing the ratio when the quote contains no usable vol signal.
        if (g%vega < 1.0e-100_dp*tol) return
        iv%vol_uncertainty = tol/g%vega
        if (iv%vol_uncertainty <= 0.01_dp) iv%status = qf_ok
    end subroutine invert_bsm

    ! Based on QuantLib 1.41 blackFormulaImpliedStdDevLiRS / ApproximationRS.
    ! See licenses/quantlib-lirs.txt. Restrict the fast path; use Brent in the wings.
    pure subroutine lirs_stddev(m,c,v,iterations,ok)
        real(dp), intent(in) :: m,c
        real(dp), intent(out) :: v
        integer, intent(out) :: iterations
        logical, intent(out) :: ok
        real(dp) :: ey,ex,aa,bb,cc,ax,bx,beta,gamma,threshold,vn,v2,q,z,root,proposal,err
        real(dp), parameter :: two_pi_inv=2/pi
        integer :: j
        v=0
        iterations=0
        ok=.false.
        if (m>1.5_dp.or.c<1.e-9_dp.or.c>0.995_dp) return
        if (m==0) then
            if (c<1.e-6_dp) then
                v=c/iphi
            else
                v=2*normal_quantile((1+c)/2)
            end if
        else
            ex=exp(m)
            ey=1/ex
            ax=exp(-(1-two_pi_inv)*m)
            bx=exp(-two_pi_inv*m)
            aa=(ax-1/ax)**2
            ! Expand the RS polynomial around the OTM premium, not intrinsic.
            ! The leading product in B is 2*(A_f + 1/A_f)*(1+ey²-R²)/ey.
            ! 1+ey²-R² = 2*ey*(1-2*c*(1-ey+c*ey)).
            bb=4*(bx+1/bx)-4*(ax+1/ax)*(1-2*c*(1-ey+c*ey))
            cc=16*c*(1-ey+c*ey)*(1-c)*(1+c*ey)
            root=sqrt(bb*bb+4*aa*cc)
            if (bb>=0) then
                if (bb+root<=0) return
                beta=2*cc/(bb+root)
            else
                if (aa<=tiny(aa)) return
                beta=(root-bb)/(2*aa)
            end if
            if (beta<=0.or.beta>=1) return
            gamma=-pi/2*log(beta)
            if (gamma<m) return
            threshold=max(0._dp,0.5_dp*(1-ex*(1-sqrt(max(0._dp,1-exp(-4*m/pi))))))
            v=sqrt(gamma+m)+sqrt(gamma-m)
            if (c<=threshold) v=2*m/v
            do j=1,32
                if (v<1.e-12_dp.or.v>max_stddev) return
                iterations=j
                v2=v*v
                q=(c+ex*cdf(-m/v-v/2)+cdf(-m/v+v/2))/2
                if (q<=0.or.q>=1) return
                z=normal_quantile(q)
                root=sqrt(z*z+2*m)
                proposal=z+root
                if (z<0) proposal=2*m/(root-z)
                vn=v+(1+2*m/v2)*(proposal-v)
                err=abs(vn-v)
                v=vn
                if (err<=2.e-13_dp*max(1._dp,v)) exit
            end do
        end if
        if (v<=0.or.v>max_stddev) return
        err=otm_ratio(m,v)
        ok=abs(err-c)<=2.e-9_dp*c
    end subroutine lirs_stddev

    ! Acklam rational normal quantile with one Halley refinement.
    pure elemental function normal_quantile(p) result(z)
        real(dp), intent(in) :: p
        real(dp) :: z,u,r,e
        real(dp), parameter :: a(6)=[-39.69683028665376_dp,220.9460984245205_dp,-275.9285104469687_dp, &
            138.3577518672690_dp,-30.66479806614716_dp,2.506628277459239_dp], &
            b(5)=[-54.47609879822406_dp,161.5858368580409_dp,-155.6989798598866_dp,66.80131188771972_dp, &
            -13.28068155288572_dp], &
            c(6)=[-.007784894002430293_dp,-.3223964580411365_dp,-2.400758277161838_dp,-2.549732539343734_dp, &
            4.374664141464968_dp,2.938163982698783_dp], &
            d(4)=[.007784695709041462_dp,.3224671290700398_dp,2.445134137142996_dp,3.754408661907416_dp]
        z=ieee_value(0.0_dp,ieee_quiet_nan)
        if (.not. ieee_is_finite(p)) return
        if (p<=0 .or. p>=1) return
        u=min(p,1-p)
        if (u<0.02425_dp) then
            r=sqrt(-2*log(u))
            z=(((((c(1)*r+c(2))*r+c(3))*r+c(4))*r+c(5))*r+c(6))/((((d(1)*r+d(2))*r+d(3))*r+d(4))*r+1)
        else
            r=(u-0.5_dp)**2
            z=(u-0.5_dp)*(((((a(1)*r+a(2))*r+a(3))*r+a(4))*r+a(5))*r+a(6))/ &
                (((((b(1)*r+b(2))*r+b(3))*r+b(4))*r+b(5))*r+1)
        end if
        e=(cdf(z)-u)/(iphi*exp(-z*z/2))
        z=z-e/(1+0.5_dp*z*e)
        if (p>0.5_dp) z=-z
    end function normal_quantile

    ! Per-row market inputs; mixed calls, puts and maturities are supported.
    pure elemental subroutine bsm_chain(side,s,k,t,r,q,quote,iv,g)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,quote
        type(iv_result), intent(out) :: iv
        type(bsm_result), intent(out) :: g
        iv = bsm_implied_vol(side,s,k,t,r,q,quote)
        g = bsm_price_greeks(side,s,k,t,r,q,iv%vol)
    end subroutine bsm_chain

    pure function status_name(status) result(name)
        integer, intent(in) :: status
        character(:), allocatable :: name
        select case(status)
        case(qf_ok)
            name = 'ok'
        case(qf_invalid)
            name = 'invalid'
        case(qf_outside_bounds)
            name = 'outside_bounds'
        case(qf_at_lower)
            name = 'at_lower_bound'
        case(qf_at_upper)
            name = 'at_upper_bound'
        case(qf_ill_conditioned)
            name = 'ill_conditioned'
        case(qf_no_convergence)
            name = 'no_convergence'
        case(qf_expired)
            name = 'expired'
        case default
            name = 'unknown_status'
        end select
    end function status_name
end module qf_equity
