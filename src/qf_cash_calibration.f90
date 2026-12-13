! Restricted European calibration around one known fixed cash event.
module qf_cash_calibration
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_ill_conditioned,black_price
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_discount, only: forward_path
    use qf_fd, only: fd_result
    use qf_local_vol_strip, only: local_vol_strip
    implicit none
    private
    real(dp), parameter :: min_vol=.03_dp,max_vol=1.2_dp,ip=1/sqrt(2*acos(-1._dp))
    type, public :: one_cash_model
        real(dp) :: spot=0,r=0,q=0,change=0,ex_date=0,cash=0,wing_mass=0
        real(dp) :: core_vol=.2_dp,wing_vol=.4_dp,post_vol=.2_dp
    end type
    type, public :: cash_calibration_quote
        integer :: side
        real(dp) :: strike,t,price
        logical :: before_cash=.false.
    end type
    type, public :: one_cash_fit
        type(one_cash_model) :: model
        real(dp) :: rms(3)=0
        integer :: status=qf_invalid,counts(3)=0
        logical :: at_bound(3)=.false.
    end type
    type, public :: cash_bid_ask_quote
        integer :: side=0
        real(dp) :: strike=0,t=0,bid=0,ask=0
        logical :: before_cash=.false.
    end type
    type, public :: one_cash_band_fit
        type(one_cash_model) :: model
        real(dp) :: vol_low(3)=0,vol_high(3)=0,widening(3)=0,price_tol=0
        integer :: status=qf_invalid,counts(3)=0,unsupported_quote=0
        logical :: feasible(3)=.false.
    end type
    type, public :: cash_quote_check
        real(dp) :: price=0,miss=0
        integer :: status=qf_invalid
    end type
    public :: fit_one_cash_model,one_cash_european,reprice_one_cash_fd
    public :: fit_one_cash_bid_ask,check_one_cash_quote
contains
    pure elemental logical function valid_model(m) result(ok)
        type(one_cash_model), intent(in) :: m
        ok=.false.
        if (.not. all(ieee_is_finite([m%spot,m%r,m%q,m%change,m%ex_date,m%cash,m%wing_mass, &
            m%core_vol,m%wing_vol,m%post_vol]))) return
        ok=m%spot>=1.e-4_dp .and. m%spot<=1.e8_dp .and. max(abs(m%r),abs(m%q))<=1 .and. &
            m%change>=1.e-5_dp .and. m%ex_date-m%change>=1.e-5_dp .and. m%ex_date<=5 .and. &
            m%cash>=1.e-5_dp*m%spot .and. m%cash<=m%spot .and. m%wing_mass>=.01_dp .and. m%wing_mass<=.49_dp .and. &
            min(m%core_vol,m%wing_vol,m%post_vol)>=min_vol .and. &
            max(m%core_vol,m%wing_vol,m%post_vol)<=max_vol
    end function valid_model

    pure elemental logical function valid_contract(side,strike,t) result(ok)
        integer, intent(in) :: side
        real(dp), intent(in) :: strike,t
        ok=.false.
        if (.not. all(ieee_is_finite([strike,t]))) return
        ok=(side==qf_call .or. side==qf_put) .and. strike>=1.e-8_dp .and. strike<=1.e9_dp .and. t>=1.e-5_dp .and. t<=5
    end function valid_contract

    pure elemental real(dp) function early_price(m,side,strike,t) result(value)
        type(one_cash_model), intent(in) :: m
        integer, intent(in) :: side
        real(dp), intent(in) :: strike,t
        real(dp) :: w1,w2,f,d
        w1=m%core_vol**2*t
        w2=m%core_vol**2*min(t,m%change)+m%wing_vol**2*max(0._dp,t-m%change)
        f=m%spot*exp((m%r-m%q)*t)
        d=exp(-m%r*t)
        value=(1-m%wing_mass)*black_price(side,f,strike,d,sqrt(w1))+m%wing_mass*black_price(side,f,strike,d,sqrt(w2))
    end function early_price

    pure elemental real(dp) function one_cash_european(m,side,strike,t,before_cash) result(value)
        type(one_cash_model), intent(in) :: m
        integer, intent(in) :: side
        real(dp), intent(in) :: strike,t
        logical, intent(in), optional :: before_cash
        real(dp) :: w1,w2,h,df,carry,sd
        logical :: before
        value=ieee_value(0._dp,ieee_quiet_nan)
        if (.not. valid_model(m) .or. .not. valid_contract(side,strike,t)) return
        before=.false.
        if (present(before_cash)) before=before_cash
        if (t<m%ex_date .or. (t==m%ex_date .and. before)) then
            value=early_price(m,side,strike,t)
        else if (t==m%ex_date) then
            value=early_price(m,side,strike+m%cash,t)
            if (side==qf_put) value=value-early_price(m,qf_put,m%cash,t)
        else
            h=t-m%ex_date
            df=exp(-m%r*h)
            carry=exp((m%r-m%q)*h)
            sd=m%post_vol*sqrt(h)
            w1=m%core_vol**2*m%ex_date
            w2=m%core_vol**2*m%change+m%wing_vol**2*(m%ex_date-m%change)
            value=exp(-m%r*m%ex_date)*((1-m%wing_mass)*post_expectation(m,side,strike,w1,df,carry,sd) &
                +m%wing_mass*post_expectation(m,side,strike,w2,df,carry,sd))
        end if
    end function one_cash_european

    pure real(dp) function post_expectation(m,side,k,w,df,carry,sd) result(value)
        ! Integrate intrinsic value analytically under the shifted/floored
        ! distribution. Numerically integrate only the remaining OTM time
        ! value, with extra knots around the narrowing zero-moneyness region.
        type(one_cash_model), intent(in) :: m
        integer, intent(in) :: side
        real(dp), intent(in) :: k,w,df,carry,sd
        integer, parameter :: n=512
        real(dp) :: f0,f,root,z0,z1,width,edges(5),a,b,h,z,s,p,subtotal
        integer :: segment,j,weight,otm
        root=sqrt(w)
        f=m%spot*exp((m%r-m%q)*m%ex_date)
        f0=f*exp(-w/2)
        z0=log(m%cash/f0)/root
        z1=log((m%cash+k/carry)/f0)/root
        width=8*sd/root
        edges=min(12._dp,max(max(-12._dp,z0),[z0,z1-width,z1,z1+width,12._dp]))
        value=black_price(side,f,m%cash+k/carry,1._dp,root)
        if (side==qf_put) value=value-black_price(qf_put,f,m%cash,1._dp,root)
        value=value*df*carry
        do segment=1,4
            a=edges(segment)
            b=edges(segment+1)
            if (a>=b) cycle
            h=(b-a)/n
            subtotal=0
            do j=0,n
                z=a+j*h
                s=max(0._dp,f0*exp(z*root)-m%cash)*carry
                p=0
                if (s>=1.e-100_dp) then
                    otm=merge(qf_put,qf_call,s>=k)
                    p=black_price(otm,s,k,df,sd)
                end if
                weight=2+2*mod(j,2)
                if (j==0 .or. j==n) weight=1
                subtotal=subtotal+weight*p*exp(-z*z/2)
            end do
            value=value+h*ip*subtotal/3
        end do
    end function post_expectation

    pure elemental logical function valid_band(m,z) result(ok)
        type(one_cash_model), intent(in) :: m
        type(cash_bid_ask_quote), intent(in) :: z
        ok=.false.
        if (.not. valid_contract(z%side,z%strike,z%t)) return
        if (.not. all(ieee_is_finite([z%bid,z%ask]))) return
        if (z%before_cash .and. z%t/=m%ex_date) return
        ok=z%bid>=0 .and. z%ask>=z%bid .and. z%ask<=1.e10_dp
    end function valid_band

    pure elemental function check_one_cash_quote(m,z) result(out)
        type(one_cash_model), intent(in) :: m
        type(cash_bid_ask_quote), intent(in) :: z
        type(cash_quote_check) :: out
        if (.not. valid_band(m,z) .or. .not. valid_model(m)) return
        out%price=one_cash_european(m,z%side,z%strike,z%t,z%before_cash)
        out%miss=max(0._dp,z%bid-out%price,out%price-z%ask)
        out%status=qf_ok
    end function check_one_cash_quote

    pure function fit_one_cash_bid_ask(setup,quotes) result(out)
        ! Each range is conditional on the preceding stages' selected vols.
        ! Widening is a minimax absolute price miss, in currency per share.
        type(one_cash_model), intent(in) :: setup
        type(cash_bid_ask_quote), intent(in) :: quotes(:)
        type(one_cash_band_fit) :: out
        integer :: group(size(quotes)),direction(size(quotes)),i,j,it
        real(dp) :: lo,hi,a,b,x,gaps(2),w,edge_lo,edge_hi
        real(dp) :: v1,v2,f,threshold
        out%model=setup
        if (size(quotes)<3 .or. size(quotes)>1024 .or. .not. valid_model(setup)) return
        do i=1,size(quotes)
            if (.not. valid_band(setup,quotes(i))) return
            j=1
            if (quotes(i)%t>setup%change) j=2
            if (quotes(i)%t>setup%ex_date) j=3
            group(i)=j
            out%counts(j)=out%counts(j)+1
        end do
        if (minval(out%counts)==0) return
        out%price_tol=1.e-9_dp*setup%spot
        direction=1
        do j=1,3
            lo=min_vol
            if (j==2) then
                lo=out%model%core_vol
                ! At ex-date after the drop, a put is a difference of two
                ! puts. Its wing vega changes sign at most once; reject a
                ! turning quote rather than misreport a single feasible band.
                f=setup%spot*exp((setup%r-setup%q)*setup%ex_date)
                v1=lo**2*setup%ex_date
                v2=lo**2*setup%change+max_vol**2*(setup%ex_date-setup%change)
                do i=1,size(quotes)
                    associate (z=>quotes(i))
                        if (z%side/=qf_put .or. z%t/=setup%ex_date .or. z%before_cash) cycle
                        threshold=log(setup%cash/f)+log((setup%cash+z%strike)/f)
                        if (threshold>=v2) then
                            direction(i)=-1
                        else if (threshold>v1) then
                            out%unsupported_quote=i
                            out%status=qf_ill_conditioned
                            return
                        end if
                    end associate
                end do
            end if
            hi=max_vol
            ! The two signed worst misses are decreasing and increasing,
            ! respectively. Their crossing (or a bound) minimizes the max.
            a=lo
            b=hi
            do it=1,36
                x=(a+b)/2
                gaps=band_gaps(out%model,quotes,group,direction,j,x)
                if (gaps(1)>gaps(2)) then
                    a=x
                else
                    b=x
                end if
            end do
            x=(a+b)/2
            gaps=band_gaps(out%model,quotes,group,direction,j,x)
            w=max(0._dp,maxval(gaps))
            gaps=band_gaps(out%model,quotes,group,direction,j,lo)
            if (maxval(gaps)<w) then
                w=max(0._dp,maxval(gaps))
                x=lo
            end if
            gaps=band_gaps(out%model,quotes,group,direction,j,hi)
            if (maxval(gaps)<w) then
                w=max(0._dp,maxval(gaps))
                x=hi
            end if
            out%widening(j)=w
            out%feasible(j)=w<=out%price_tol
            ! Include a price tolerance in the reported range (also makes a
            ! locked interval robust to the finite search resolution).
            w=max(w,out%price_tol)
            a=lo
            b=x
            do it=1,36
                gaps=band_gaps(out%model,quotes,group,direction,j,(a+b)/2)
                if (gaps(1)>w) then
                    a=(a+b)/2
                else
                    b=(a+b)/2
                end if
            end do
            edge_lo=b
            a=x
            b=hi
            do it=1,36
                gaps=band_gaps(out%model,quotes,group,direction,j,(a+b)/2)
                if (gaps(2)>w) then
                    b=(a+b)/2
                else
                    a=(a+b)/2
                end if
            end do
            edge_hi=a
            out%vol_low(j)=edge_lo
            out%vol_high(j)=edge_hi
            call set_vol(out%model,j,(edge_lo+edge_hi)/2)
        end do
        out%status=qf_ok
    end function fit_one_cash_bid_ask

    pure function band_gaps(model,quotes,group,direction,j,x) result(gaps)
        type(one_cash_model), intent(in) :: model
        type(cash_bid_ask_quote), intent(in) :: quotes(:)
        integer, intent(in) :: group(:),direction(:),j
        real(dp), intent(in) :: x
        real(dp) :: gaps(2),p,delta(2)
        integer :: i
        type(one_cash_model) :: m
        m=model
        call set_vol(m,j,x)
        gaps=-huge(1._dp)
        do i=1,size(quotes)
            if (group(i)/=j) cycle
            associate (z=>quotes(i))
                p=one_cash_european(m,z%side,z%strike,z%t,z%before_cash)
                delta=[z%bid-p,p-z%ask]
                if (direction(i)<0) delta=delta(2:1:-1)
                gaps=max(gaps,delta)
            end associate
        end do
    end function band_gaps

    pure function fit_one_cash_model(setup,quotes) result(out)
        ! A triangular identification problem: early quotes set core vol;
        ! remaining through-event quotes set wing vol; later quotes set post vol.
        type(one_cash_model), intent(in) :: setup
        type(cash_calibration_quote), intent(in) :: quotes(:)
        type(one_cash_fit) :: out
        integer :: group(size(quotes)),i,j,step
        real(dp) :: a,b,c,d,fc,fd,x,r0,r1,lo
        real(dp), parameter :: phi=(sqrt(5._dp)-1)/2
        out%model=setup
        if (size(quotes)<3 .or. size(quotes)>1024 .or. .not. valid_model(setup)) return
        do i=1,size(quotes)
            if (.not. valid_contract(quotes(i)%side,quotes(i)%strike,quotes(i)%t)) return
            if (.not. ieee_is_finite(quotes(i)%price)) return
            if (quotes(i)%price<0 .or. quotes(i)%price>1.e10_dp) return
            if (quotes(i)%before_cash .and. quotes(i)%t/=setup%ex_date) return
            j=1
            if (quotes(i)%t>setup%change) j=2
            if (quotes(i)%t>setup%ex_date) j=3
            group(i)=j
            out%counts(j)=out%counts(j)+1
        end do
        if (minval(out%counts)==0) return
        do j=1,3
            lo=min_vol
            if (j==2) lo=out%model%core_vol
            a=lo
            b=max_vol
            c=b-phi*(b-a)
            d=a+phi*(b-a)
            fc=cost(out%model,quotes,group,j,c)
            fd=cost(out%model,quotes,group,j,d)
            do step=1,43
                if (fc<fd) then
                    b=d
                    d=c
                    fd=fc
                    c=b-phi*(b-a)
                    fc=cost(out%model,quotes,group,j,c)
                else
                    a=c
                    c=d
                    fc=fd
                    d=a+phi*(b-a)
                    fd=cost(out%model,quotes,group,j,d)
                end if
            end do
            x=(a+b)/2
            r0=cost(out%model,quotes,group,j,lo)
            r1=cost(out%model,quotes,group,j,max_vol)
            if (x-lo<1.e-6_dp .or. max_vol-x<1.e-6_dp) out%at_bound(j)=.true.
            if (max(r0,r1)<=min(r0,r1)+1.e-20_dp) then
                out%status=qf_ill_conditioned
                return
            end if
            out%rms(j)=sqrt(cost(out%model,quotes,group,j,x)/out%counts(j))*setup%spot
            call set_vol(out%model,j,x)
        end do
        out%status=qf_ok
    end function fit_one_cash_model

    pure subroutine set_vol(m,j,x)
        type(one_cash_model), intent(inout) :: m
        integer, intent(in) :: j
        real(dp), intent(in) :: x
        select case(j)
        case(1)
            m%core_vol=x
        case(2)
            m%wing_vol=x
        case(3)
            m%post_vol=x
        end select
    end subroutine set_vol

    pure real(dp) function cost(model,quotes,group,j,x) result(value)
        type(one_cash_model), intent(in) :: model
        type(cash_calibration_quote), intent(in) :: quotes(:)
        integer, intent(in) :: group(:),j
        real(dp), intent(in) :: x
        type(one_cash_model) :: m
        integer :: i
        m=model
        call set_vol(m,j,x)
        value=0
        do i=1,size(quotes)
            if (group(i)/=j) cycle
            associate (z=>quotes(i))
                value=value+((one_cash_european(m,z%side,z%strike,z%t,z%before_cash)-z%price)/m%spot)**2
            end associate
        end do
    end function cost

    pure function reprice_one_cash_fd(m,side,strike,t,space_steps,time_steps,before_cash) result(out)
        type(one_cash_model), intent(in) :: m
        integer, intent(in) :: side(:),space_steps,time_steps
        real(dp), intent(in) :: strike(:),t
        logical, optional, intent(in) :: before_cash
        type(fd_result) :: out(size(strike))
        type(cash_dividends) :: d
        type(forward_path) :: rpath
        real(dp) :: input(8,1),mesh,nan
        logical :: before
        integer :: stat
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=fd_result(nan,nan,nan,qf_invalid,.false.,.false.,0)
        if (.not. valid_model(m) .or. .not. valid_contract(qf_call,1._dp,t)) return
        before=.false.
        if (present(before_cash)) before=before_cash
        if (t>=m%ex_date) then
            call make_cash_dividends([m%ex_date],[m%cash],d,stat)
        else
            call make_cash_dividends([real(dp)::],[real(dp)::],d,stat)
        end if
        if (stat/=qf_ok) return
        if (t>m%change .and. t>m%ex_date) then
            rpath%ends=[m%change,m%ex_date,t]
        else if (t>m%change) then
            rpath%ends=[m%change,t]
        else
            rpath%ends=[t]
        end if
        rpath%rates=spread(m%r,1,size(rpath%ends))
        input(:,1)=[m%spot,m%r-m%q,m%change,m%ex_date,m%core_vol,m%wing_vol,m%post_vol,m%wing_mass]
        mesh=sqrt((1-m%wing_mass)*m%core_vol**2+m%wing_mass*m%wing_vol**2)
        mesh=max(mesh,m%post_vol)
        out=local_vol_strip(side,m%spot,strike,t,m%r,m%q,local_sigma,input,mesh,space_steps,time_steps, &
            american=.false.,dividends=d,concentrated=.true.,rate_path=rpath,expiry_before_cash=before)
    end function reprice_one_cash_fd

    pure real(dp) function local_sigma(t,s,input) result(vol)
        real(dp), intent(in) :: t,s,input(:,:)
        real(dp) :: v1,v2,k,lr,prob,core,wing
        core=input(5,1)**2
        wing=input(6,1)**2
        if (t<=input(3,1)) then
            vol=input(5,1)
        else if (t<input(4,1)) then
            k=log(s/input(1,1))-input(2,1)*t
            v1=core*t
            v2=core*input(3,1)+wing*(t-input(3,1))
            prob=input(8,1)
            lr=log(prob/(1-prob))+.5_dp*log(v1/v2)+.5_dp*((k+v1/2)**2/v1-(k+v2/2)**2/v2)
            if (lr>=0) then
                prob=1/(1+exp(-lr))
            else
                prob=exp(lr)/(1+exp(lr))
            end if
            vol=sqrt(core+(wing-core)*prob)
        else
            vol=input(7,1)
        end if
    end function local_sigma
end module qf_cash_calibration
