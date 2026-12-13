! Common safeguarded inversion for the flat-carry approximations.
module qf_american_approx_iv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,iv_result,qf_call,qf_put,qf_ok,qf_invalid,qf_at_lower,qf_ill_conditioned,&
                         qf_outside_bounds,qf_no_convergence,qf_expired
    use qf_ju_zhong, only: ju_zhong_price,ju_zhong_result
    use qf_baw, only: baw_price,baw_result
    use qf_bjerksund, only: bjerksund_price,bjerksund_result
    implicit none
    private
    integer, parameter, public :: approx_ju=1,approx_baw=2,approx_bjerksund=3
    public :: approx_implied_vol
contains
    pure elemental function approx_implied_vol(side,s,k,t,r,q,quote,method,quote_tol,max_vol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,quote
        integer, intent(in), optional :: method
        real(dp), intent(in), optional :: quote_tol,max_vol
        type(iv_result) :: out
        real(dp) :: nan,lo,hi,mid,lower,upper,p,eps,limit,qtol,dv,vl,vh,pl,ph,slope
        integer :: m,st,i
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=iv_result(nan,nan,nan,qf_invalid)
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([s,k,t,r,q,quote]))) return
        if (min(s,k)<1.e-100_dp.or.max(s,k)>1.e100_dp.or.t<0.or.t>1.e6_dp.or.quote<0) return
        m=approx_ju
        if (present(method)) m=method
        if (m<approx_ju.or.m>approx_bjerksund) return
        if (t==0) then
            out%status=qf_expired
            return
        end if
        eps=1.e-12_dp*max(s,k)
        qtol=0
        if (present(quote_tol)) then
            if (.not.ieee_is_finite(quote_tol)) return
            if (quote_tol<0) return
            qtol=quote_tol
        end if
        limit=min(4._dp,32/sqrt(t))
        if (present(max_vol)) then
            if (.not.ieee_is_finite(max_vol)) return
            if (max_vol<=0) return
            limit=min(max_vol,32/sqrt(t))
        end if
        call value_at(m,side,s,k,t,r,q,0._dp,lower,st)
        out%status=st
        if (st/=qf_ok) return
        if (quote<lower-eps) then
            out%status=qf_outside_bounds
            return
        end if
        if (quote<=lower+eps) then
            ! A zero-volatility or immediate-exercise price need not identify an IV.
            out%status=qf_at_lower
            out%price_error=lower-quote
            return
        end if
        lo=0
        hi=min(.5_dp,limit)
        do
            call value_at(m,side,s,k,t,r,q,hi,upper,st)
            out%status=st
            if (st/=qf_ok) return
            if (upper>=quote) exit
            if (hi>=limit) then
                out%status=qf_outside_bounds
                return
            end if
            hi=min(limit,2*hi)
        end do
        do i=1,100
            mid=.5_dp*(lo+hi)
            call value_at(m,side,s,k,t,r,q,mid,p,st)
            out%status=st
            if (st/=qf_ok) return
            if (hi-lo<1.e-11_dp*max(1._dp,mid)) exit
            if (p<quote) then
                lo=mid
            else
                hi=mid
            end if
        end do
        out%status=qf_no_convergence
        if (abs(p-quote)>8*eps) return ! No root across a numerical jump.
        out%vol=mid
        out%price_error=p-quote
        out%status=qf_ill_conditioned
        dv=max(1.e-5_dp,mid*1.e-4_dp)
        vl=max(0._dp,mid-dv)
        vh=min(limit,mid+dv)
        if (vh<=vl) return
        call value_at(m,side,s,k,t,r,q,vl,pl,st)
        if (st/=qf_ok) return
        call value_at(m,side,s,k,t,r,q,vh,ph,st)
        if (st/=qf_ok) return
        slope=(ph-pl)/(vh-vl)
        if (slope<=sqrt(epsilon(1._dp))*max(s,k)) return
        out%vol_uncertainty=max(eps,qtol)/slope
        out%status=qf_ok
    end function

    pure elemental subroutine value_at(method,side,s,k,t,r,q,vol,p,status)
        integer, intent(in) :: method,side
        real(dp), intent(in) :: s,k,t,r,q,vol
        real(dp), intent(out) :: p
        integer, intent(out) :: status
        type(ju_zhong_result) :: j
        type(baw_result) :: a
        type(bjerksund_result) :: b
        select case(method)
        case(approx_ju)
            j=ju_zhong_price(side,s,k,t,r,q,vol)
            p=j%price
            status=j%status
        case(approx_baw)
            a=baw_price(side,s,k,t,r,q,vol)
            p=a%price
            status=a%status
        case default
            b=bjerksund_price(side,s,k,t,r,q,vol)
            p=b%price
            status=b%status
        end select
        if (status==qf_ok.and..not.ieee_is_finite(p)) status=qf_no_convergence
    end subroutine
end module
