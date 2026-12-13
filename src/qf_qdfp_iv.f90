! qf-equity extension: seed with Ju–Zhong, verify with native QdFp.
module qf_qdfp_iv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,iv_result,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence, &
                         qf_at_lower,qf_outside_bounds,qf_expired,qf_ill_conditioned
    use qf_qdfp, only: qdfp_price,qdfp_result,qdfp_domain
    use qf_american_approx_iv, only: approx_implied_vol
    implicit none
    private
    integer, parameter, public :: qdiv_seed_confirmed=1,qdiv_full=2,qdiv_seed_then_full=3
    type, public :: qdfp_iv_result
        real(dp) :: vol,vol_lo,vol_hi,price_lo,price_hi,seed_vol
        integer :: status,route,positive_vol_evals
    end type
    type :: inputs
        integer :: side
        real(dp) :: s,k,t,r,q,quote,scale
    end type
    type :: bracket
        real(dp) :: lo,hi,fl,fh,cap
        logical :: has_hi
    end type
    public :: qdfp_implied_vol
contains
    pure elemental function qdfp_implied_vol(side,s,k,t,r,q,quote,seeded,vol_tol,price_tol,max_vol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,quote
        logical, intent(in), optional :: seeded
        real(dp), intent(in), optional :: vol_tol,price_tol,max_vol
        type(qdfp_iv_result) :: out
        type(qdfp_result) :: zero
        type(iv_result) :: seed
        type(inputs) :: x
        type(bracket) :: b
        integer :: st,i,next_probe,route
        real(dp) :: nan,normalize,vtol,ptol,limit,seed_tol,fs,slope,center,f,v,width
        logical :: fast,started

        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=qdfp_iv_result(nan,nan,nan,nan,nan,nan,qf_invalid,0,0)
        if (side/=qf_call.and.side/=qf_put) return
        if (.not.all(ieee_is_finite([s,k,t,r,q,quote]))) return
        if (min(s,k)<1.e-100_dp.or.max(s,k)>1.e100_dp.or.t<0.or.quote<0) return
        if (t==0) then
            out%status=qf_expired
            return
        end if
        if (t>100.or.min(r,q)<0.or.max(r,q)>5) then
            out%status=qdfp_domain
            return
        end if
        normalize=max(s,k)
        x=inputs(side,s,k,t,r,q,quote,normalize)
        vtol=.00025_dp
        ptol=1.e-5_dp
        limit=4
        if (present(vol_tol)) then
            if (.not.ieee_is_finite(vol_tol)) return
            if (vol_tol<1.e-9_dp.or.vol_tol>.5_dp) return
            vtol=vol_tol
        end if
        if (present(price_tol)) then
            if (.not.ieee_is_finite(price_tol)) return
            if (price_tol<=0.or.price_tol>normalize) return
            ptol=price_tol/normalize
            if (ptol<1.e-13_dp) return
        end if
        if (present(max_vol)) then
            if (.not.ieee_is_finite(max_vol)) return
            if (max_vol<1.e-7_dp.or.max_vol>5) return
            limit=max_vol
        end if
        if (limit*sqrt(t)>10) limit=10/sqrt(t)
        fast=.true.
        if (present(seeded)) fast=seeded
        zero=qdfp_price(side,s,k,t,r,q,0._dp)
        out%status=zero%status
        if (zero%status/=qf_ok) return
        if (quote>merge(s,k,side==qf_call)) then
            out%status=qf_outside_bounds
            return
        end if
        if ((quote-zero%price)/normalize< -1.e-12_dp) then
            out%status=qf_outside_bounds
            return
        end if
        if ((quote-zero%price)/normalize<=1.e-12_dp) then
            out%status=qf_at_lower
            return
        end if
        ! Near an active exercise floor, tiny numerical premium wiggles can
        ! generate several apparent roots even when one tight local bracket
        ! exists. Do not declare those quotes identifiable.
        if (side*(s-k)>0.and.((side==qf_call.and.q>0).or.(side==qf_put.and.r>0))) then
            if ((quote-zero%price)/normalize<1.e-6_dp) then
                out%status=qf_ill_conditioned
                return
            end if
        end if
        b=bracket(0._dp,limit,(zero%price-quote)/normalize,0._dp,limit,.false.)
        started=.false.
        if (fast) then
            seed_tol=ptol*normalize
            seed=approx_implied_vol(side,s,k,t,r,q,quote,quote_tol=seed_tol,max_vol=limit)
            if (seed%status==qf_ok) then
                out%seed_vol=seed%vol
                slope=ptol/seed%vol_uncertainty
                if (slope>1.e-7_dp.and.seed%vol<limit) then
                    started=.true.
                    call sample(x,seed%vol,fs,st,out%positive_vol_evals)
                    if (st==qf_ok) then
                        call save_bracket(b,seed%vol,fs)
                        center=seed%vol-fs/slope
                        call probe(x,b,center,slope,vtol,ptol,out%positive_vol_evals)
                        if (narrow(b,vtol,ptol)) then
                            call finish(x,b,qdiv_seed_confirmed,out)
                            return
                        end if
                    end if
                end if
            end if
        end if
        route=merge(qdiv_seed_then_full,qdiv_full,started)
        out%route=route
        ! Establish an upper bracket, keeping successful trials from the fast path.
        v=min(limit,max(.5_dp,2*b%lo))
        do while (.not.b%has_hi)
            call sample(x,v,f,st,out%positive_vol_evals)
            out%status=st
            if (st/=qf_ok) return
            call save_bracket(b,v,f)
            if (b%has_hi) exit
            if (v>=limit) then
                out%status=qf_outside_bounds
                return
            end if
            v=min(limit,2*v)
        end do
        next_probe=2
        do i=1,80
            if (narrow(b,vtol,ptol)) then
                call finish(x,b,route,out)
                return
            end if
            width=b%hi-b%lo
            if (width<=8*epsilon(1._dp)*b%hi) exit
            slope=(b%fh-b%fl)/width
            v=.5_dp*(b%lo+b%hi)
            if (mod(i,5)/=0.and.slope>0) v=min(b%hi-.01_dp*width,max(b%lo+.01_dp*width,b%lo-b%fl/slope))
            call sample(x,v,f,st,out%positive_vol_evals)
            out%status=st
            if (st/=qf_ok) return
            call save_bracket(b,v,f)
            if (i<next_probe.or.abs(f)>ptol.or.slope<=1.e-7_dp) cycle
            center=v-f/slope
            call probe(x,b,center,slope,vtol,ptol,out%positive_vol_evals)
            next_probe=i+4
        end do
        out%status=qf_no_convergence
    end function

    pure elemental subroutine sample(x,v,f,st,n)
        type(inputs), intent(in) :: x
        real(dp), intent(in) :: v
        real(dp), intent(out) :: f
        integer, intent(out) :: st
        integer, intent(inout) :: n
        type(qdfp_result) :: p
        n=n+1
        p=qdfp_price(x%side,x%s,x%k,x%t,x%r,x%q,v)
        st=p%status
        f=0
        if (st/=qf_ok) return
        if (.not.ieee_is_finite(p%price)) then
            st=qf_no_convergence
            return
        end if
        f=(p%price-x%quote)/x%scale
    end subroutine

    pure elemental subroutine save_bracket(b,v,f)
        type(bracket), intent(inout) :: b
        real(dp), intent(in) :: v,f
        if (f>=0.and.v>b%lo.and.v<=b%hi) then
            b%hi=v
            b%fh=f
            b%has_hi=.true.
        else if (f<0.and.v>b%lo.and.v<b%hi) then
            b%lo=v
            b%fl=f
        end if
    end subroutine

    pure elemental subroutine probe(x,b,center,slope,vtol,ptol,n)
        type(inputs), intent(in) :: x
        type(bracket), intent(inout) :: b
        real(dp), intent(in) :: center,slope,vtol,ptol
        integer, intent(inout) :: n
        real(dp) :: rad,vl,vh,f
        integer :: st
        if (center<=0.or.center>=b%cap) return
        if (center<b%lo-2*vtol.or.center>b%hi+2*vtol) return
        rad=min(.95_dp*vtol,.45_dp*ptol/slope)
        vl=max(b%lo,center-rad)
        vh=min(b%hi,center+rad)
        if (vh<=vl) return
        if (vl>b%lo) then
            call sample(x,vl,f,st,n)
            if (st==qf_ok) call save_bracket(b,vl,f)
        end if
        if (vh>b%lo.and.(vh<b%hi.or..not.b%has_hi)) then
            call sample(x,vh,f,st,n)
            if (st==qf_ok) call save_bracket(b,vh,f)
        end if
    end subroutine

    pure elemental logical function narrow(b,vtol,ptol)
        type(bracket), intent(in) :: b
        real(dp), intent(in) :: vtol,ptol
        narrow=b%has_hi.and.b%hi-b%lo<=2*vtol.and.max(abs(b%fl),abs(b%fh))<=ptol
    end function

    pure elemental subroutine finish(x,b,route,out)
        type(inputs), intent(in) :: x
        type(bracket), intent(in) :: b
        integer, intent(in) :: route
        type(qdfp_iv_result), intent(inout) :: out
        out%route=route
        out%vol_lo=b%lo
        out%vol_hi=b%hi
        out%price_lo=x%quote+b%fl*x%scale
        out%price_hi=x%quote+b%fh*x%scale
        out%status=qf_ill_conditioned
        if ((b%fh-b%fl)/(b%hi-b%lo)<=1.e-7_dp) return
        ! Return the midpoint: under local monotonicity the fixed-point root
        ! is within half the width, regardless of interpolation curvature.
        out%vol=.5_dp*(b%lo+b%hi)
        out%status=qf_ok
    end subroutine
end module
