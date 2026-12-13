! Native Bachelier formula, normal IV and bid/ask calibration.
module qf_bachelier
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_outside_bounds,qf_at_lower,qf_expired
    implicit none
    private
    real(dp), parameter :: root2=sqrt(2._dp),pi=acos(-1._dp),phi0=1/sqrt(2*pi)
    type, public :: normal_result
        real(dp) :: price,delta,gamma,vega
        integer :: status
    end type
    type, public :: normal_iv_result
        real(dp) :: vol,reprice_error
        integer :: status
    end type
    type, public :: normal_iv_band
        real(dp) :: lo,hi
        integer :: status
    end type
    type, public :: normal_band_fit
        real(dp) :: lo,hi,vol,widening,max_violation
        integer :: status,valid_rows
    end type
    public :: normal_price,normal_iv,normal_quote_band,fit_normal_quote_strip
contains
    pure elemental logical function good_market(side,f,k,t,df) result(ok)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k,t,df
        ok=.false.
        if (side/=qf_call .and. side/=qf_put) return
        if (.not. all(ieee_is_finite([f,k,t,df]))) return
        ok=max(abs(f),abs(k))<=1.e60_dp .and. (t==0 .or. t>=1.e-24_dp) .and. t<=100 .and. &
            df>=1.e-40_dp .and. df<=1.e40_dp
    end function

    pure elemental real(dp) function time_value(m,sd) result(v)
        real(dp), intent(in) :: m,sd
        real(dp) :: z
        v=0
        if (sd<=0 .or. m>38*sd) return
        z=m/sd
        ! Evaluate the small OTM value directly. Avoid subtracting two large
        ! ITM premiums or underflowing the normal CDF before scaling it.
        v=(sd*phi0)*exp(-.5_dp*z*z)*(1-z*sqrt(pi/2)*erfc_scaled(z/root2))
    end function

    pure elemental function normal_price(side,f,k,t,df,vol) result(g)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k,t,df,vol
        type(normal_result) :: g
        real(dp) :: nan,m,sd,z,phi
        nan=ieee_value(0._dp,ieee_quiet_nan)
        g=normal_result(nan,nan,nan,nan,qf_invalid)
        if (.not. good_market(side,f,k,t,df)) return
        if (.not. ieee_is_finite(vol)) return
        if (vol<0 .or. vol>1.e160_dp) return
        m=f-k
        sd=vol*sqrt(t)
        g%price=df*(max(0._dp,side*m)+time_value(abs(m),sd))
        g%status=qf_ok
        if (t==0) g%status=qf_expired
        if (sd<=0) return
        z=sign(38._dp,m)
        if (abs(m)<38*sd) z=m/sd
        phi=phi0*exp(-.5_dp*z*z)
        g%delta=side*(df*.5_dp)*erfc(-side*z/root2)
        g%vega=(df*sqrt(t))*phi
        if (sd>=1.e-260_dp) g%gamma=(df*phi)/sd
    end function

    pure elemental function normal_iv(side,f,k,t,df,quote) result(iv)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k,t,df,quote
        type(normal_iv_result) :: iv
        real(dp) :: nan,lower,hi,lo,x,m,target,a
        integer :: j
        nan=ieee_value(0._dp,ieee_quiet_nan)
        iv=normal_iv_result(nan,nan,qf_invalid)
        if (.not. good_market(side,f,k,t,df)) return
        if (.not. ieee_is_finite(quote)) return
        if (quote>1.e100_dp) return
        lower=df*max(0._dp,side*(f-k))
        if (quote<lower) then
            iv%status=qf_outside_bounds
            return
        end if
        if (t==0) then
            iv%status=qf_expired
            if (quote/=lower) iv%status=qf_outside_bounds
            return
        end if
        if (quote==lower) then
            iv=normal_iv_result(0._dp,0._dp,qf_at_lower)
            return
        end if
        m=abs(f-k)
        target=(quote-lower)/df
        if (m==0) then
            x=target/phi0
        else
            ! h(m,sd) >= sd*phi(0) - m/2 since d h / d m >= -1/2.
            hi=(target+m/2)/phi0
            lo=0
            do j=1,1100
                x=lo+(hi-lo)/2
                a=time_value(m,x)
                if (a==target .or. x==lo .or. x==hi) exit
                if (a<target) then
                    lo=x
                else
                    hi=x
                end if
                if (hi-lo<=8*epsilon(x)*x) exit
            end do
        end if
        iv=normal_iv_result(x/sqrt(t),df*(time_value(m,x)-target),qf_ok)
    end function

    pure elemental function normal_quote_band(side,f,k,t,df,bid,ask) result(band)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k,t,df,bid,ask
        type(normal_iv_band) :: band
        type(normal_iv_result) :: b,a
        real(dp) :: lower,nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        band=normal_iv_band(nan,nan,qf_invalid)
        if (.not. good_market(side,f,k,t,df) .or. .not. good_quote(bid,ask)) return
        lower=df*max(0._dp,side*(f-k))
        if (ask<lower) then
            band%status=qf_outside_bounds
            return
        end if
        if (t==0) then
            band%status=qf_expired
            if (bid>lower) band%status=qf_outside_bounds
            return
        end if
        b=normal_iv(side,f,k,t,df,max(bid,lower))
        a=normal_iv(side,f,k,t,df,ask)
        band=normal_iv_band(b%vol,a%vol,qf_ok)
    end function

    pure elemental logical function good_quote(bid,ask) result(ok)
        real(dp), intent(in) :: bid,ask
        ok=.false.
        if (.not. all(ieee_is_finite([bid,ask]))) return
        ok=bid>=0 .and. ask>=bid .and. ask<=1.e100_dp
    end function

    ! Uniform (same $/bbl on bid and ask) minimum widening over well-formed rows.
    ! An ask below intrinsic is a genuine inconsistency, not a missing row.
    pure subroutine fit_normal_quote_strip(side,f,k,t,df,bid,ask,fit,bands)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: f,k(:),t,df,bid(:),ask(:)
        type(normal_band_fit), intent(out) :: fit
        type(normal_iv_band), intent(out) :: bands(size(k))
        real(dp) :: lower(size(k)),m(size(k)),p(size(k)),miss_b,miss_a,nan,l,h,x,vl,vh
        logical :: valid(size(k)),clean
        integer :: j
        nan=ieee_value(0._dp,ieee_quiet_nan)
        fit=normal_band_fit(nan,nan,nan,nan,nan,qf_invalid,0)
        bands=normal_iv_band(nan,nan,qf_invalid)
        if (size(side)/=size(k) .or. size(bid)/=size(k) .or. size(ask)/=size(k) .or. size(k)==0) return
        valid=good_market(side,f,k,t,df) .and. good_quote(bid,ask)
        if (.not. any(valid)) return
        fit%valid_rows=count(valid)
        bands=normal_quote_band(side,f,k,t,df,bid,ask)
        lower=0
        m=0
        where(valid)
            lower=df*max(0._dp,side*(f-k))
            m=abs(f-k)
        end where
        if (t==0) then
            fit%widening=max(0._dp,maxval(bid-lower,mask=valid),maxval(lower-ask,mask=valid))
            fit%max_violation=fit%widening
            fit%status=qf_expired
            if (fit%widening>0) fit%status=qf_outside_bounds
            return
        end if
        clean=all(bands%status==qf_ok .or. .not. valid)
        if (clean) then
            vl=maxval(bands%lo,mask=valid)
            vh=minval(bands%hi,mask=valid)
            if (vl<=vh) then
                fit=normal_band_fit(vl,vh,vl+(vh-vl)/2,0._dp,0._dp,qf_ok,count(valid))
                return
            end if
        end if
        ! Across quotes max(bid-P) decreases; max(P-ask) increases.
        ! Their crossing minimizes the maximum violation, unless already
        ! crossed at zero volatility. Work in terminal dollar std deviation.
        l=0
        h=(maxval(bid,mask=valid)/df+maxval(m)/2)/phi0
        miss_b=maxval(bid-lower,mask=valid)
        miss_a=maxval(lower-ask,mask=valid)
        x=0
        if (miss_b>miss_a) then
            do j=1,1100
                x=l+(h-l)/2
                p=lower+df*time_value(m,x)
                miss_b=maxval(bid-p,mask=valid)
                miss_a=maxval(p-ask,mask=valid)
                if (miss_b==miss_a .or. x==l .or. x==h) exit
                if (miss_b>miss_a) then
                    l=x
                else
                    h=x
                end if
                if (h-l<=8*epsilon(x)*x) exit
            end do
        end if
        fit%vol=x/sqrt(t)
        fit%widening=max(0._dp,miss_b,miss_a)
        fit%max_violation=fit%widening
        fit%status=qf_outside_bounds
    end subroutine
end module
