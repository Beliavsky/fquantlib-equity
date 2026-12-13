! QuantLib 1.44 KahaleSmileSection/SmileSectionUtils, interpolating path.
! Copyright (C) 2013, 2015 Peter Caspers. See licenses/quantlib-kahale.txt.
module qf_kahale
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,normal_quantile, &
        bsm_implied_vol,iv_result
    implicit none
    private
    real(dp), parameter :: phi_scale=1/sqrt(2._dp),eps=epsilon(1._dp)
    type :: piece
        real(dp) :: f=0,s=0,a=0,b=0
        logical :: exp_tail=.false.,left_tail=.false.
    end type
    type, public :: kahale_smile
        private
        type(piece), allocatable :: curve(:)
        real(dp), allocatable :: k(:)
        real(dp) :: shifted_forward=0,shift=0
    end type
    type, public :: kahale_quote
        real(dp) :: price,digital,iv
        integer :: status,iv_status
    end type
    public :: fit_kahale, kahale_price
contains
    ! Inputs: sorted strikes and undiscounted call premiums in price units.
    ! First/last are inclusive, one-based retained input indices.
    pure subroutine fit_kahale(f,strike,call,smile,first,last,status,shift,exponential,force_first,force_last)
        real(dp), intent(in) :: f,strike(:),call(:)
        type(kahale_smile), intent(out) :: smile
        integer, intent(out) :: first,last,status
        real(dp), intent(in), optional :: shift
        logical, intent(in), optional :: exponential
        integer, intent(in), optional :: force_first,force_last
        real(dp), allocatable :: x(:),c(:),d(:)
        type(piece), allocatable :: curve(:)
        real(dp) :: h,fs,p,lower,upper,q
        logical :: exp_right,ok
        integer :: n,center,i,j,l,r,keep_l,keep_r,fail
        status=qf_invalid
        first=0
        last=0
        n=size(strike)
        if (n<3.or.n>4096.or.size(call)/=n) return
        if (.not.all(ieee_is_finite([f,strike,call]))) return
        h=0
        if (present(shift)) h=shift
        if (.not.ieee_is_finite(h)) return
        if (h<0.or.max(h,abs(f),maxval(abs(strike)),maxval(abs(call)))>1.e70_dp) return
        fs=f+h
        if (fs<1.e-70_dp) return
        x=[0._dp,(strike+h)/fs]
        c=[1._dp,call/fs]
        if (x(2)<1.e-10_dp.or.x(n+1)>1.e6_dp.or.maxval(abs(c))>1.e6_dp) return
        if (any(x(2:)-x(:n)<1.e-11_dp)) return
        exp_right=.false.
        if (present(exponential)) exp_right=exponential
        keep_l=2
        keep_r=n+1
        if (present(force_first)) then
            if (force_first<1.or.force_first>n) return
            keep_l=force_first+1
        end if
        if (present(force_last)) then
            if (force_last<1.or.force_last>n) return
            keep_r=force_last+1
        end if
        if (keep_l>=keep_r) return
        status=qf_no_convergence
        center=count(x<1-2*eps)+1
        center=max(keep_l,min(keep_r-1,center))
        do while (center<keep_r)
            if (good(center,center,center+1,x,c)) exit
            center=center+1
        end do
        l=center
        r=center
        do i=center+1,keep_r
            if (.not.good(l,i,i,x,c).or..not.good(l,i-1,i,x,c)) exit
            r=i
        end do
        do i=center-1,keep_l,-1
            if (.not.good(i,i,r,x,c).or..not.good(i,i+1,r,x,c)) exit
            l=i
        end do
        ! Refit both adjacent pieces when a wing is forced or trimmed.
        ! No silent deletion of internal points: keep a contiguous core.
        do while (r>l)
            allocate(d(l:r),curve(0:r-l+1))
            d(l)=.5_dp*((c(l)-1)/x(l)+(c(l+1)-c(l))/(x(l+1)-x(l)))
            do i=l+1,r-1
                d(i)=.5_dp*((c(i)-c(i-1))/(x(i)-x(i-1))+(c(i+1)-c(i))/(x(i+1)-x(i)))
            end do
            d(r)=.5_dp*(c(r)-c(r-1))/(x(r)-x(r-1))
            call wing(.true.,x(l),c(l),d(l),.false.,curve(0),ok)
            if (.not.ok) then
                l=l+1
                deallocate(d,curve)
                cycle
            end if
            call wing(.false.,x(r),c(r),d(r),exp_right,curve(r-l+1),ok)
            if (.not.ok) then
                r=r-1
                deallocate(d,curve)
                cycle
            end if
            fail=0
            do i=l,r-1
                call interior(x(i),x(i+1),c(i),c(i+1),d(i),d(i+1),curve(i-l+1),ok)
                if (.not.ok) then
                    fail=i
                    exit
                end if
            end do
            if (fail==0) then
                smile%curve=curve
                smile%k=x(l:r)
                smile%shift=h
                smile%shifted_forward=fs
                first=l-1
                last=r-1
                status=qf_ok
                return
            end if
            ! A degenerate interval separates two candidate contiguous cores.
            if (center<=fail) then
                r=fail
            else
                l=fail+1
            end if
            deallocate(d,curve)
        end do
    end subroutine fit_kahale

    pure logical function good(l,i,r,x,c) result(ok)
        integer, intent(in) :: l,i,r
        real(dp), intent(in) :: x(:),c(:)
        real(dp) :: d1,d2
        integer :: j
        j=1
        if (i>l) j=i-1
        d1=(c(i)-c(j))/(x(i)-x(j))
        ok=d1>=-1-32*eps.and.d1<=32*eps
        if (i>=r) return
        d2=(c(i+1)-c(i))/(x(i+1)-x(i))
        ok=ok.and.d1<=d2+32*eps.and.d2<=32*eps
    end function good

    pure elemental real(dp) function ncdf(z) result(p)
        real(dp), intent(in) :: z
        p=.5_dp*erfc(-z*phi_scale)
    end function ncdf

    pure elemental real(dp) function blk(f,k,s,side) result(p)
        real(dp), intent(in) :: f,k,s
        integer, intent(in) :: side
        real(dp) :: d2
        if (s<eps.or.k<=0.or.f<=0) then
            p=max(real(side,dp)*(f-k),0._dp)
        else
            d2=log(f/k)/s-.5_dp*s
            p=side*(f*ncdf(side*(d2+s))-k*ncdf(side*d2))
        end if
    end function blk

    pure elemental real(dp) function value(part,k) result(c)
        type(piece), intent(in) :: part
        real(dp), intent(in) :: k
        if (part%exp_tail) then
            c=exp(part%b-part%a*(k-part%f))
        else if (part%left_tail.and.k<part%f) then
            ! Stable left-wing representation, down to the lower endpoint.
            c=1-k+blk(part%f,k,part%s,qf_put)
        else
            c=blk(part%f,k,part%s,qf_call)+part%a*k+part%b
        end if
    end function value

    pure subroutine wing(left,k,c,d,exponential,out,ok)
        logical, intent(in) :: left,exponential
        real(dp), intent(in) :: k,c,d
        type(piece), intent(out) :: out
        logical, intent(out) :: ok
        real(dp) :: z,lo,hi,s,f,p,target
        integer :: i
        ok=.false.
        if (d>=-eps.or.d<=-1+eps) return
        if (.not.left.and.exponential) then
            if (c<1.e-100_dp) return
            out%exp_tail=.true.
            out%a=-d/c
            out%b=log(c)
            out%f=k
            ok=.true.
            return
        end if
        target=c
        if (left) target=c+k-1
        if (target<=4*eps) return
        z=normal_quantile(-d)
        lo=0
        hi=5
        if (quote(hi)<target) return
        do i=1,65
            s=(lo+hi)/2
            p=quote(s)
            if (p<target) then
                lo=s
            else
                hi=s
            end if
        end do
        out%s=s
        out%f=k*exp(s*(z+.5_dp*s))
        if (left) out%b=1-out%f
        out%left_tail=left
        ok=.true.
    contains
        pure real(dp) function quote(v) result(p)
            real(dp), intent(in) :: v
            real(dp) :: f0
            f0=k*exp(v*(z+.5_dp*v))
            p=blk(f0,k,v,merge(qf_put,qf_call,left))
        end function quote
    end subroutine wing

    pure subroutine interior(k0,k1,c0,c1,d0,d1,out,ok)
        real(dp), intent(in) :: k0,k1,c0,c1,d0,d1
        type(piece), intent(out) :: out
        logical, intent(out) :: ok
        type(piece) :: tmp
        real(dp) :: lo,hi,a,v0,v1,v,sec
        integer :: i
        ok=.false.
        sec=(c1-c0)/(k1-k0)
        if (abs(d1-d0)<1.e-13_dp) then
            if (abs(sec-d0)>1.e-13_dp) return
            out%a=sec
            out%b=c0-sec*k0
            ok=.true.
            return
        end if
        if (d0>sec+32*eps.or.d1<sec-32*eps) return
        lo=d1+4*eps
        hi=1+d0-4*eps
        if (lo>=hi) return
        call trial(lo,tmp,v0,ok)
        if (.not.ok) return
        call trial(hi,tmp,v1,ok)
        if (.not.ok) return
        if ((v0<0).eqv.(v1<0)) then
            ok=.false.
            return
        end if
        do i=1,65
            a=(lo+hi)/2
            call trial(a,out,v,ok)
            if (.not.ok) return
            if (abs(v)<8*eps*max(1._dp,abs(c1))) return
            if ((v<0).eqv.(v0<0)) then
                lo=a
            else
                hi=a
            end if
        end do
        ok=abs(v)<1.e-10_dp
    contains
        pure subroutine trial(a,part,res,valid)
            real(dp), intent(in) :: a
            type(piece), intent(out) :: part
            real(dp), intent(out) :: res
            logical, intent(out) :: valid
            real(dp) :: z0,z1,logf
            valid=.false.
            res=0
            if (min(a-d0,a-d1)<=0.or.max(a-d0,a-d1)>=1) return
            z0=normal_quantile(a-d0)
            z1=normal_quantile(a-d1)
            if (z0<=z1) return
            part%s=log(k1/k0)/(z0-z1)
            logf=log(k0)+part%s*(z0+.5_dp*part%s)
            if (logf>35) return
            part%f=exp(logf)
            part%a=a
            ! Integrate the Black derivative difference in a stable way
            ! via separate lower-strike put values for ITM calls.
            part%b=c0-a*k0-blk(part%f,k0,part%s,qf_call)
            if (part%f>=k1) then
                res=c0-c1+(a-1)*(k1-k0)+blk(part%f,k1,part%s,qf_put)-blk(part%f,k0,part%s,qf_put)
            else
                res=value(part,k1)-c1
            end if
            valid=.true.
        end subroutine trial
    end subroutine interior

    pure elemental function kahale_price(smile,side,strike,discount,t) result(q)
        type(kahale_smile), intent(in) :: smile
        integer, intent(in) :: side
        real(dp), intent(in) :: strike,discount,t
        type(kahale_quote) :: q
        type(iv_result) :: iv
        type(piece) :: p
        real(dp) :: nan,k,c,put,otm,dc
        integer :: lo,hi,mid,i,j
        nan=ieee_value(0._dp,ieee_quiet_nan)
        q=kahale_quote(nan,nan,nan,qf_invalid,qf_invalid)
        if (.not.allocated(smile%curve)) return
        if (side/=qf_put.and.side/=qf_call) return
        if (.not.all(ieee_is_finite([strike,discount,t]))) return
        if (abs(strike)>1.e70_dp.or.discount<=0.or.discount>1.e20_dp.or.t<0.or.t>100) return
        k=(strike+smile%shift)/smile%shifted_forward
        if (k<0.or.k>1.e12_dp) return
        hi=size(smile%k)
        if (k<smile%k(1)) then
            i=0
        else if (k>=smile%k(hi)) then
            i=hi
        else
            lo=1
            do while (hi-lo>1)
                mid=(hi+lo)/2
                if (k<smile%k(mid)) then
                    hi=mid
                else
                    lo=mid
                end if
            end do
            i=lo
        end if
        p=smile%curve(i)
        c=value(p,k)
        put=c+k-1
        if (i==0) put=blk(p%f,k,p%s,qf_put)
        if (min(c,put)< -2.e-10_dp.or.c>1+2.e-10_dp) then
            q%status=qf_no_convergence
            return
        end if
        if (p%exp_tail) then
            dc=p%a*c
        else if (k==0) then
            dc=1-p%a
        else if (p%s<=eps) then
            dc=merge(1._dp,0._dp,k<p%f)-p%a
        else
            dc=ncdf(log(p%f/k)/p%s-.5_dp*p%s)-p%a
        end if
        q%price=discount*smile%shifted_forward*max(0._dp,merge(c,put,side==qf_call))
        q%digital=dc
        q%status=qf_ok
        if (k<=0.or.t<=0) return
        j=merge(qf_call,qf_put,k>=1)
        otm=max(0._dp,merge(c,put,j==qf_call))
        iv=bsm_implied_vol(j,1._dp,k,t,0._dp,0._dp,otm)
        q%iv=iv%vol
        q%iv_status=iv%status
    end function kahale_price
end module qf_kahale
