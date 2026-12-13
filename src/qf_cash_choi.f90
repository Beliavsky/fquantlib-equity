! Healy cash-date basket and Choi conditioning adapted from QuantLib 1.44.
! Copyright (C) 2024, 2025 Klaus Spanderen. See licenses/quantlib-cash-choi.txt.
module qf_cash_choi
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put,black_price
    use qf_choi_math, only: symmetric_eigensystem, hermite
    implicit none
    private
    integer, parameter :: max_cash=8,max_dim=max_cash+1,max_order=64
    real(dp), parameter :: invsqrt2=1/sqrt(2._dp)
    type, public :: choi_cash_schedule
        private
        integer :: n=0,status=qf_invalid
        real(dp) :: t=0,rate=0,yield=0,vol=0,t0_cash=0
        real(dp) :: times(max_cash)=0,cash(max_cash)=0
    end type
    type, public :: choi_cash_result
        real(dp) :: price
        integer :: nodes,status
    end type
    type, public :: choi_cash_floor_cache
        private
        type(choi_cash_schedule) :: anchor
        type(choi_cash_result) :: correction=choi_cash_result(0._dp,0,qf_invalid)
        real(dp) :: spot=0,effort=10
        integer :: budget=2000
    end type
    public :: prepare_choi_cash,cash_dividend_choi_price
    public :: prepare_choi_cash_floor,choi_cash_floor_correction
contains
    pure function prepare_choi_cash(t,r,q,vol,times,cash) result(out)
        real(dp), intent(in) :: t,r,q,vol,times(:),cash(:)
        type(choi_cash_schedule) :: out
        integer :: i,j
        if (size(times)/=size(cash).or.size(times)>1024) return
        if (.not.all(ieee_is_finite([t,r,q,vol,times,cash]))) return
        if (t<0.or.t>30.or.vol<0.or.vol>5.or.max(abs(r),abs(q))>2) return
        if (abs((r-q)*t)>10.or.abs(q*t)>10.or.vol*sqrt(t)>5) return
        if (any(times<0).or.any(cash<0).or.any(cash>1.e20_dp)) return
        out%t=t
        out%rate=r
        out%yield=q
        out%vol=vol
        do i=1,size(cash)
            if (cash(i)==0.or.times(i)>t) cycle
            if (times(i)==0) then
                out%t0_cash=out%t0_cash+cash(i)
                cycle
            end if
            j=1
            do while(j<=out%n)
                if (out%times(j)>=times(i)) exit
                j=j+1
            end do
            if (j<=out%n) then
                if (out%times(j)==times(i)) then
                    out%cash(j)=out%cash(j)+cash(i)
                    cycle
                end if
            end if
            if (out%n==max_cash) return
            out%times(j+1:out%n+1)=out%times(j:out%n)
            out%cash(j+1:out%n+1)=out%cash(j:out%n)
            out%times(j)=times(i)
            out%cash(j)=cash(i)
            out%n=out%n+1
        end do
        out%status=qf_ok
    end function

    pure elemental function prepare_choi_cash_floor(sched,spot,effort,budget) result(cache)
        type(choi_cash_schedule), intent(in) :: sched
        real(dp), intent(in) :: spot
        real(dp), optional, intent(in) :: effort
        integer, optional, intent(in) :: budget
        type(choi_cash_floor_cache) :: cache
        cache%anchor=sched
        cache%anchor%t=0
        if (sched%n>0) cache%anchor%t=sched%times(sched%n)
        cache%spot=spot
        if (present(effort)) cache%effort=effort
        if (present(budget)) cache%budget=budget
        cache%correction=cash_dividend_choi_signed(cache%anchor,qf_put,spot,0._dp, &
            effort=cache%effort,budget=cache%budget)
    end function

    pure elemental function choi_cash_floor_correction(sched,spot,effort,budget,cache) result(out)
        type(choi_cash_schedule), intent(in) :: sched
        real(dp), intent(in) :: spot
        real(dp), optional, intent(in) :: effort
        integer, optional, intent(in) :: budget
        type(choi_cash_floor_cache), optional, intent(in) :: cache
        type(choi_cash_result) :: out
        type(choi_cash_floor_cache) :: fresh
        real(dp) :: u,lam
        integer :: n,limit
        out=choi_cash_result(ieee_value(0._dp,ieee_quiet_nan),0,qf_invalid)
        if (sched%status/=qf_ok.or..not.ieee_is_finite(spot)) return
        if (present(cache)) then
            n=sched%n
            lam=10
            limit=2000
            if (present(effort)) lam=effort
            if (present(budget)) limit=budget
            if (.not.all(ieee_is_finite([lam,cache%effort,cache%spot]))) return
            if (spot/=cache%spot.or.lam/=cache%effort.or.limit/=cache%budget) return
            if (n/=cache%anchor%n.or.sched%t0_cash/=cache%anchor%t0_cash) return
            if (sched%rate/=cache%anchor%rate.or.sched%yield/=cache%anchor%yield.or. &
                sched%vol/=cache%anchor%vol) return
            if (any(sched%times(:n)/=cache%anchor%times(:n)).or. &
                any(sched%cash(:n)/=cache%anchor%cash(:n))) return
            out=cache%correction
            out%nodes=0
            u=cache%anchor%t
        else
            fresh=prepare_choi_cash_floor(sched,spot,effort,budget)
            out=fresh%correction
            u=fresh%anchor%t
        end if
        ! The signed stock's deficit grows multiplicatively after the last cash date.
        if (out%status==qf_ok) out%price=out%price*exp(-sched%yield*(sched%t-u))
    end function

    pure elemental function cash_dividend_choi_price(sched,side,spot,strike,escrowed,effort,budget, &
        zero_floor,floor_cache) result(out)
        type(choi_cash_schedule), intent(in) :: sched
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike
        logical, optional, intent(in) :: escrowed,zero_floor
        real(dp), optional, intent(in) :: effort
        integer, optional, intent(in) :: budget
        type(choi_cash_floor_cache), optional, intent(in) :: floor_cache
        type(choi_cash_result) :: out,correction
        type(choi_cash_schedule) :: validation
        real(dp) :: dfr,upper,price,tol,fwd
        logical :: floor
        floor=.false.
        if (present(zero_floor)) floor=zero_floor
        if (floor.and.present(escrowed)) then
            if (escrowed) then
                out=choi_cash_result(ieee_value(0._dp,ieee_quiet_nan),0,qf_invalid)
                return
            end if
        end if
        if (.not.ieee_is_finite(strike)) then
            out=choi_cash_result(ieee_value(0._dp,ieee_quiet_nan),0,qf_invalid)
            return
        end if
        if (floor.and.side==qf_put.and.strike==0._dp) then
            validation=sched
            validation%n=0
            out=cash_dividend_choi_signed(validation,qf_call,spot,strike,effort=effort,budget=budget)
            if (out%status==qf_ok) out=choi_cash_result(0._dp,0,qf_ok)
            return
        end if
        out=cash_dividend_choi_signed(sched,side,spot,strike,escrowed,effort,budget)
        if (.not.floor.or.side/=qf_put.or.out%status/=qf_ok) return
        dfr=exp(-sched%rate*sched%t)
        upper=dfr*strike
        if (spot<=sched%t0_cash) then
            out=choi_cash_result(upper,0,qf_ok)
        else if (sched%vol==0) then
            fwd=(spot-sched%t0_cash-sum(sched%cash(:sched%n)* &
                exp(-(sched%rate-sched%yield)*sched%times(:sched%n))))*exp(-sched%yield*sched%t)
            out=choi_cash_result(max(upper-max(fwd,0._dp),0._dp),0,qf_ok)
        else
            correction=choi_cash_floor_correction(sched,spot,effort,budget,floor_cache)
            if (correction%status/=qf_ok) then
                out=choi_cash_result(ieee_value(0._dp,ieee_quiet_nan),out%nodes+correction%nodes,correction%status)
                return
            end if
            if (correction%price==0) return
            price=out%price-correction%price
            tol=128*epsilon(1._dp)*max(out%price,correction%price)
            if (price<=tol.or.price>upper+tol) then
                out=choi_cash_result(ieee_value(0._dp,ieee_quiet_nan),out%nodes+correction%nodes,qf_no_convergence)
            else
                out=choi_cash_result(min(price,upper),out%nodes+correction%nodes,qf_ok)
            end if
        end if
    end function

    pure elemental function cash_dividend_choi_signed(sched,side,spot,strike,escrowed,effort,budget) result(out)
        type(choi_cash_schedule), intent(in) :: sched
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike
        logical, optional, intent(in) :: escrowed
        real(dp), optional, intent(in) :: effort
        integer, optional, intent(in) :: budget
        type(choi_cash_result) :: out
        integer :: n,j,limit,ns
        real(dp) :: f(max_dim),v(max_dim),ts(max_dim),carry,adj,dfq,dfr,par,work,k,scale,lam,basket
        logical :: escrow,ok
        out=choi_cash_result(ieee_value(0._dp,ieee_quiet_nan),0,qf_invalid)
        if (sched%status/=qf_ok.or.(side/=qf_call.and.side/=qf_put)) return
        if (.not.all(ieee_is_finite([spot,strike]))) return
        if (spot<1.e-20_dp.or.spot>1.e20_dp.or.strike<0.or.strike>1.e20_dp) return
        lam=10
        if (present(effort)) lam=effort
        if (.not.ieee_is_finite(lam)) return
        if (lam<=0.or.lam>100) return
        limit=2000
        if (present(budget)) limit=budget
        if (limit<1.or.limit>100000) return
        escrow=.false.
        if (present(escrowed)) escrow=escrowed
        carry=sched%rate-sched%yield
        dfq=exp(-sched%yield*sched%t)
        dfr=exp(-sched%rate*sched%t)
        k=spot-sched%t0_cash
        n=sched%n
        ts(:n)=sched%times(:n)
        f(:n)=sched%cash(:n)*exp(-carry*ts(:n))
        adj=k-sum(f(:n))
        if (escrow.and.adj<=0) return
        if (sched%vol==0.or.sched%t==0.or.escrow.or.n==0) then
            if (sched%vol==0.or.sched%t==0.or.adj<=0.or.strike==0) then
                work=max(0._dp,side*(dfq*adj-dfr*strike))
            else
                work=black_price(side,adj*dfq/dfr,strike,dfr,sched%vol*sqrt(sched%t))
            end if
            if (.not.ieee_is_finite(work)) return
            out=choi_cash_result(work,0,qf_ok)
            return
        end if
        if (strike>0) then
            j=max(1,n)
            if (ts(j)==sched%t) then
                f(j)=f(j)+strike*exp(-carry*sched%t)
            else
                n=n+1
                ts(n)=sched%t
                f(n)=strike*exp(-carry*sched%t)
            end if
        end if
        par=k-sum(f(:n))
        if (k<=0) then
            out=choi_cash_result(dfq*max(0._dp,side*par),0,qf_ok)
            return
        end if
        v(:n)=sched%vol**2*ts(:n)
        if (n==1) then
            ! Swapped basket put/call under the stock numeraire.
            work=black_price(-side,f(1),k,dfq,sqrt(v(1)))
            if (.not.ieee_is_finite(work)) return
            out=choi_cash_result(work,0,qf_ok)
            return
        end if
        if (minval(v(:n))<1.e-16_dp) return
        scale=max(k,sum(f(:n)))
        call choi_basket(f(:n)/scale,v(:n),k/scale,lam,limit,basket,ns,ok)
        out%status=qf_no_convergence
        out%nodes=ns
        if (.not.ok) return
        work=scale*basket
        if (side==qf_put) work=work-par
        if (work< -1.e-10_dp*scale) return
        out=choi_cash_result(dfq*max(work,0._dp),ns,qf_ok)
    end function

    pure elemental real(dp) function normcdf(x) result(y)
        real(dp), intent(in) :: x
        y=.5_dp*erfc(-x*invsqrt2)
    end function

    pure subroutine conditional_put(a,b,k,v,delta)
        real(dp), intent(in) :: a(:),b(:),k
        real(dp), intent(out) :: v,delta(:)
        real(dp) :: w(size(a)),low,hi,z,err,g,step
        integer :: i
        low=-40
        hi=40
        if (sum(a*exp(b*(hi-b/2)))<=k) then
            v=max(0._dp,k-sum(a))
            delta=-1
            return
        else if (sum(a*exp(b*(low-b/2)))>=k) then
            v=0
            delta=0
            return
        end if
        z=0
        do i=1,70
            w=a*exp(b*(z-b/2))
            err=sum(w)-k
            if (abs(err)<2.e-14_dp*k.or.hi-low<2.e-13_dp) exit
            if (err>0) then
                hi=z
            else
                low=z
            end if
            g=sum(b*w)
            step=(low+hi)/2
            if (g>1.e-100_dp) step=z-err/g
            if (step<=low.or.step>=hi) then
                z=(low+hi)/2
            else
                z=step
            end if
        end do
        delta=-normcdf(z-b)
        v=max(0._dp,k*normcdf(z)+sum(a*delta))
    end subroutine

    pure subroutine choi_basket(f,var,k,effort,budget,price,nodes,ok)
        real(dp), intent(in) :: f(:),var(:),k,effort
        integer, intent(in) :: budget
        real(dp), intent(out) :: price
        integer, intent(out) :: nodes
        logical, intent(out) :: ok
        integer :: n,d,i,j,l,order(size(f)-1),idx(size(f)-1)
        real(dp) :: sig(size(f),size(f)),u(size(f),size(f)),eig(size(f)),g(size(f)),b(size(f))
        real(dp) :: fac(size(f),size(f)-1),vx(size(f)),x(size(f)-1),vol(size(f)-1),shift(size(f))
        real(dp) :: wn(max_order,size(f)-1),xn(max_order,size(f)-1),scale,w,coef,p,df(size(f)),a(size(f))
        real(dp) :: delta(size(f)),forward_ratio(size(f)),total
        logical :: good
        ok=.false.
        nodes=0
        price=0
        n=size(f)
        d=n-1
        if (sum(f)<=1.e-100_dp) return
        g=f/sum(f)
        g=g/sqrt(sum(g*g))
        do i=1,n
            sig(:,i)=min(var,var(i))
        end do
        b=matmul(sig,g)
        scale=sqrt(dot_product(g,b))
        if (scale<=0) return
        b=b/scale
        do i=1,n
            sig(:,i)=sig(:,i)-b*b(i)
        end do
        call symmetric_eigensystem(sig,eig,u,good)
        if (.not.good.or.minval(eig)< -1.e-12_dp*maxval(var)) return
        vol=sqrt(max(0._dp,eig(:d)))
        do i=1,d
            fac(:,i)=u(:,i)*vol(i)
        end do
        vx=sum(fac**2,dim=2)/2
        coef=effort/scale
        do l=1,400
            do i=1,d
                order(i)=min(max_order+1,nint(min(1.e6_dp,1+coef*vol(i))))
            end do
            total=product(real(order,dp))
            if (total<=budget.and.maxval(order)<=max_order) exit
            coef=.90_dp*coef
        end do
        if (l>400) return
        do i=1,d
            j=order(i)
            call hermite(j,xn(:j,i),wn(:j,i),good)
            if (.not.good) return
        end do
        nodes=int(total)
        delta=0
        forward_ratio=0
        idx=1
        do l=1,nodes
            w=1
            do i=1,d
                x(i)=xn(idx(i),i)
                w=w*wn(idx(i),i)
            end do
            shift=exp(matmul(fac,x)-vx)
            a=f*shift
            call conditional_put(a,b,k,p,df)
            price=price+w*p
            delta=delta+w*shift*df
            forward_ratio=forward_ratio+w*shift
            do i=1,d
                idx(i)=idx(i)+1
                if (idx(i)<=order(i)) exit
                idx(i)=1
            end do
        end do
        price=price-sum(delta*f*(forward_ratio-1))
        ok=ieee_is_finite(price)
    end subroutine
end module
