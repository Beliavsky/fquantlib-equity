! qf-equity extension: deterministic Bermudan rollback using static
! replication of the piecewise-linear early-exercise premium with European VG options.
module qf_vg_bermudan
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,qf_expired
    use qf_exercise, only: exercise_schedule,exercise_event_grid,max_exercise_dates
    use qf_cash, only: cash_dividends,make_cash_dividends,cash_event_grid,merge_cash_decisions,max_cash_events
    use qf_dates, only: valid_day,actual_365_fixed
    use qf_discount, only: discount_curve,discount_point,discount_at,curve_valuation_day,curve_valuation_mismatch
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_discount_strip
    implicit none
    private
    type, public :: vg_bermudan_result
        real(dp) :: price,european,premium
        integer :: status,grid_points
    end type
    public :: vg_bermudan_price,vg_bermudan_strip
    public :: vg_bermudan_dated_price,vg_bermudan_dated_strip
contains
    pure function vg_bermudan_price(side,s,k,t,r,q,model,exercise,half_points,log_span, &
        dividends,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q
        type(vg_parameters), intent(in) :: model
        type(exercise_schedule), optional, intent(in) :: exercise
        type(cash_dividends), optional, intent(in) :: dividends
        logical, optional, intent(in) :: exercise_before_cash,expiry_before_cash
        integer, optional, intent(in) :: half_points
        real(dp), optional, intent(in) :: log_span
        type(vg_bermudan_result) :: out,one(1)
        one=vg_bermudan_strip([side],s,[k],t,r,q,model,exercise,half_points,log_span, &
            dividends,exercise_before_cash,expiry_before_cash)
        out=one(1)
    end function vg_bermudan_price

    ! Flat deterministic carry. Supplied dates are additional exercise
    ! opportunities; expiry is implicit. Every strike uses the same dates.
    pure function vg_bermudan_strip(side,s,k,t,r,q,model,exercise,half_points,log_span, &
        dividends,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),t,r,q
        type(vg_parameters), intent(in) :: model
        type(exercise_schedule), optional, intent(in) :: exercise
        type(cash_dividends), optional, intent(in) :: dividends
        logical, optional, intent(in) :: exercise_before_cash,expiry_before_cash
        integer, optional, intent(in) :: half_points
        real(dp), optional, intent(in) :: log_span
        type(vg_bermudan_result) :: out(size(k))
        real(dp), allocatable :: tau(:),dates(:),times(:),cash_times(:),amounts(:),nodes(:),drops(:)
        integer, allocatable :: tags(:)
        logical :: allow_now
        integer :: status,first
        out=invalid_result(qf_invalid)
        if (.not. all(ieee_is_finite([t,r,q]))) return
        if (t<0 .or. t>30 .or. max(abs(r),abs(q))>1) return
        allocate(dates(0))
        if (present(exercise)) then
            call exercise_event_grid(exercise,t,tau,status,dates)
            if (status/=qf_ok) return
        end if
        allow_now=.false.
        if (size(dates)>0) allow_now=dates(1)==0
        first=merge(2,1,allow_now)
        times=[0._dp,dates(first:),t]
        call vg_cash_events(dividends,t,expiry_before_cash,cash_times,amounts,status)
        if (status/=qf_ok) return
        if (size(amounts)>0) then
            call merge_cash_decisions(times,cash_times,amounts,nodes,drops,tags)
            out=vg_cash_rollback(side,s,k,nodes,exp(-r*nodes),exp(-q*nodes),model,allow_now, &
                tags>1,drops,half_points,log_span,exercise_before_cash)
            return
        end if
        out=vg_rollback(side,s,k,times,exp(-r*times),exp(-q*times),model,allow_now,half_points,log_span)
    end function vg_bermudan_strip

    pure function vg_bermudan_dated_price(side,s,k,expiry,rate_curve,yield_curve,model, &
        exercise_days,half_points,log_span,cash_days,cash_amounts,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: s,k
        type(discount_curve), intent(in) :: rate_curve,yield_curve
        type(vg_parameters), intent(in) :: model
        integer, optional, intent(in) :: exercise_days(:),half_points,cash_days(:)
        real(dp), optional, intent(in) :: log_span,cash_amounts(:)
        logical, optional, intent(in) :: exercise_before_cash,expiry_before_cash
        type(vg_bermudan_result) :: out,one(1)
        one=vg_bermudan_dated_strip([side],s,[k],expiry,rate_curve,yield_curve,model, &
            exercise_days,half_points,log_span,cash_days,cash_amounts,exercise_before_cash,expiry_before_cash)
        out=one(1)
    end function vg_bermudan_dated_price

    pure function vg_bermudan_dated_strip(side,s,k,expiry,rate_curve,yield_curve,model, &
        exercise_days,half_points,log_span,cash_days,cash_amounts,exercise_before_cash,expiry_before_cash) result(out)
        integer, intent(in) :: side(:),expiry
        real(dp), intent(in) :: s,k(:)
        type(discount_curve), intent(in) :: rate_curve,yield_curve
        type(vg_parameters), intent(in) :: model
        integer, optional, intent(in) :: exercise_days(:),half_points,cash_days(:)
        real(dp), optional, intent(in) :: log_span,cash_amounts(:)
        logical, optional, intent(in) :: exercise_before_cash,expiry_before_cash
        type(vg_bermudan_result) :: out(size(k))
        real(dp), allocatable :: times(:),rf(:),yf(:),cash_times(:),amounts(:),nodes(:),drops(:)
        integer, allocatable :: days(:),tags(:)
        type(discount_point) :: rate,yield
        type(cash_dividends) :: dividends
        logical :: allow_now
        integer :: asof,i,n,first,status
        asof=curve_valuation_day(rate_curve)
        out=invalid_result(qf_invalid)
        if (.not. valid_day(expiry) .or. .not. valid_day(asof)) return
        if (asof/=curve_valuation_day(yield_curve)) then
            out=invalid_result(curve_valuation_mismatch)
            return
        end if
        if (present(exercise_days)) then
            n=size(exercise_days)
            if (n>max_exercise_dates) return
            if (any(exercise_days<asof) .or. any(exercise_days>=expiry)) return
            if (any(exercise_days(2:)<=exercise_days(:n-1))) return
        end if
        rate=discount_at(rate_curve,expiry)
        yield=discount_at(yield_curve,expiry)
        if (rate%status/=qf_ok) then
            out=invalid_result(rate%status)
            return
        else if (yield%status/=qf_ok) then
            out=invalid_result(yield%status)
            return
        end if
        allow_now=.false.
        days=[asof,expiry]
        if (present(exercise_days)) then
            if (size(exercise_days)>0) allow_now=exercise_days(1)==asof
            first=merge(2,1,allow_now)
            days=[asof,exercise_days(first:),expiry]
        end if
        times=actual_365_fixed(asof,days)
        if (present(cash_days) .neqv. present(cash_amounts)) return
        if (present(cash_days)) then
            if (size(cash_days)>max_cash_events .or. size(cash_days)/=size(cash_amounts)) return
            if (any(cash_days<=asof) .or. any(cash_days>expiry)) return
            call make_cash_dividends(actual_365_fixed(asof,cash_days),cash_amounts,dividends,status)
            if (status/=qf_ok) return
            call vg_cash_events(dividends,times(size(times)),expiry_before_cash,cash_times,amounts,status)
            if (status/=qf_ok) return
            if (size(amounts)>0) then
                call merge_cash_decisions(times,cash_times,amounts,nodes,drops,tags)
                times=nodes
                days=asof+nint(365*times)
            end if
        end if
        n=size(days)
        allocate(rf(n),yf(n))
        rf(1)=1
        yf(1)=1
        rf(n)=rate%discount
        yf(n)=yield%discount
        do i=2,n-1
            rate=discount_at(rate_curve,days(i))
            yield=discount_at(yield_curve,days(i))
            if (rate%status/=qf_ok) then
                out=invalid_result(rate%status)
                return
            else if (yield%status/=qf_ok) then
                out=invalid_result(yield%status)
                return
            end if
            rf(i)=rate%discount
            yf(i)=yield%discount
        end do
        if (allocated(nodes)) then
            out=vg_cash_rollback(side,s,k,times,rf,yf,model,allow_now,tags>1,drops,half_points,log_span,exercise_before_cash)
        else
            out=vg_rollback(side,s,k,times,rf,yf,model,allow_now,half_points,log_span)
        end if
    end function vg_bermudan_dated_strip

    pure elemental function invalid_result(status) result(out)
        integer, intent(in) :: status
        type(vg_bermudan_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=vg_bermudan_result(nan,nan,nan,status,0)
    end function invalid_result

    pure function vg_rollback(side,s,k,times,rf,yields,model,allow_now,half_points,log_span) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),times(:),rf(:),yields(:)
        type(vg_parameters), intent(in) :: model
        logical, intent(in) :: allow_now
        integer, optional, intent(in) :: half_points
        real(dp), optional, intent(in) :: log_span
        type(vg_bermudan_result) :: out(size(k))
        type(vg_result), allocatable :: euro(:),quote(:)
        real(dp), allocatable :: grid(:),strikes(:),value(:,:),kinks(:),otm(:),continuation(:),euro_grid(:)
        integer, allocatable :: rights(:)
        logical :: eligible(size(k)),active(2),deterministic,never_call,never_put
        integer, parameter :: side_col(2)=[qf_call,qf_put]
        integer :: n,m,i,j,c,at,last,status,first
        real(dp) :: nan,dx,span,t,dt,last_dt,df,yf,ff,px,x,early,lo(2),hi(2),put_cash,put_slope,call_slope,rest,parity
        real(dp) :: rest_df,rest_yf,last_df,last_yf
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=vg_bermudan_result(nan,nan,nan,qf_invalid,0)
        if (size(side)/=size(k) .or. size(k)==0 .or. size(k)>4096) return
        m=256
        span=3._dp
        if (present(half_points)) m=half_points
        if (present(log_span)) span=log_span
        if (.not. ieee_is_finite(span)) return
        if (m<32 .or. m>1023 .or. span<.25_dp .or. span>5.5_dp) return
        last=size(times)
        t=times(last)
        first=merge(1,2,allow_now)
        euro=variance_gamma_discount_strip(side,s,k,t,rf(last),yields(last),model)
        eligible=euro%status==qf_ok .or. euro%status==qf_expired
        do j=1,size(k)
            out(j)%status=euro(j)%status
            if (eligible(j)) out(j)=vg_bermudan_result(euro(j)%price,euro(j)%price,0._dp,euro(j)%status,0)
        end do
        if (.not. any(eligible) .or. first==last) return
        never_call=all(rf(last)<=rf(first:last-1)) .and. all(yields(last)>=yields(first:last-1))
        never_put=all(rf(last)>=rf(first:last-1)) .and. all(yields(last)<=yields(first:last-1))
        deterministic=(model%nu==0 .and. model%sigma==0) .or. (model%sigma==0 .and. model%theta==0)
        active=.false.
        do j=1,size(k)
            if (.not. eligible(j)) cycle
            ! For these signs the expiry value dominates immediate
            ! exercise by the discounted-forward lower bound.
            if (side(j)==qf_call .and. never_call) cycle
            if (side(j)==qf_put .and. never_put) cycle
            if (deterministic) then
                px=out(j)%price
                do i=first,last-1
                    early=max(0._dp,side(j)*(s*yields(i)-k(j)*rf(i)))
                    px=max(px,early)
                end do
                out(j)%price=px
                out(j)%premium=px-out(j)%european
            else if (last==2) then
                out(j)%price=max(out(j)%price,max(0._dp,side(j)*(s-k(j))))
                out(j)%premium=out(j)%price-out(j)%european
            else if (abs(log(s/k(j)))>span) then
                out(j)%price=nan
                out(j)%premium=nan
                out(j)%status=qf_invalid
            else
                active(merge(1,2,side(j)==qf_call))=.true.
                out(j)%price=nan
                out(j)%premium=nan
                out(j)%status=qf_no_convergence
            end if
        end do
        if (.not. any(active)) return
        n=2*m+1
        if (int(n,int64)*n*(size(times)-1)*count(active)>400000000_int64) return
        allocate(grid(n),value(n,2),strikes(2*n-1),rights(2*n-1),kinks(n),otm(2*n-1), &
            continuation(n),euro_grid(n),stat=status)
        if (status/=0) return
        dx=span/m
        grid=exp(real([(i,i=-m,m)],dp)*dx)
        strikes=exp(real([(i,i=1-n,n-1)],dp)*dx)
        lo=0
        hi=0
        value=0
        put_cash=1
        put_slope=-1
        call_slope=1
        last_dt=-1
        last_df=-1
        last_yf=-1
        do at=size(times)-1,1,-1
            dt=times(at+1)-times(at)
            df=rf(at+1)/rf(at)
            yf=yields(at+1)/yields(at)
            if (max(abs(log(df)),abs(log(yf)))>dt+32*epsilon(1._dp)) return
            ff=yf/df
            if (at<size(times)-1 .and. (any(value>0) .or. any(lo/=0) .or. any(hi/=0))) then
                if (abs(dt-last_dt)>8*epsilon(t)*t .or. abs(df-last_df)>8*epsilon(df)*df .or. &
                    abs(yf-last_yf)>8*epsilon(yf)*yf) then
                    ! Use the out-of-the-money side so deep intrinsic values
                    ! do not cancel against the slope change terms.
                    rights=merge(qf_put,qf_call,strikes<=ff)
                    quote=variance_gamma_discount_strip(rights,1._dp,strikes,dt,df,yf,model)
                    if (any(quote%status/=qf_ok)) return
                    otm=quote%price
                    last_dt=dt
                    last_df=df
                    last_yf=yf
                end if
                do c=1,2
                    if (.not. active(c)) cycle
                    if (.not. any(value(:,c)>0) .and. lo(c)==0 .and. hi(c)==0) cycle
                    call slope_changes(grid,value(:,c),lo(c),hi(c),kinks)
                    do i=1,n
                        ! Linear interpolation in spot; kinks are option positions.
                        ! Put-call parity absorbs the ITM intrinsic parts into
                        ! the value of the interpolant at F.
                        px=interp(ff*grid(i),grid,value(:,c),lo(c),hi(c),dx)
                        continuation(i)=max(0._dp,df*px+grid(i)*dot_product(kinks,otm(n+1-i:2*n-i)))
                    end do
                    value(:,c)=continuation
                end do
            end if
            if (at==1) exit

            ! Roll back only the early-exercise premium. The European
            ! part is evaluated analytically at each decision and at spot.
            rest=t-times(at)
            rest_df=rf(last)/rf(at)
            rest_yf=yields(last)/yields(at)
            rights(:n)=merge(qf_put,qf_call,grid*rest_yf>=rest_df)
            quote=variance_gamma_discount_strip(rights(:n),1._dp,1/grid,rest,rest_df,rest_yf,model)
            if (any(quote%status/=qf_ok)) return
            euro_grid=grid*quote%price
            do c=1,2
                if (.not. active(c)) cycle
                do i=1,n
                    parity=grid(i)*rest_yf-rest_df
                    early=max(0._dp,side_col(c)*(grid(i)-1))-euro_grid(i)-max(0._dp,side_col(c)*parity)
                    value(i,c)=max(value(i,c),early)
                end do
            end do

            ! Bermudan slopes minus European slopes. In the high call
            ! tail compare stock coefficients; in the low put tail
            ! first compare discounted strikes, then stock coefficients.
            call_slope=max(1._dp,call_slope*yf)
            put_slope=put_slope*yf
            put_cash=put_cash*df
            if (put_cash<1) then
                put_slope=-1
            else if (put_cash==1) then
                put_slope=max(-1._dp,put_slope)
            end if
            put_cash=max(1._dp,put_cash)
            hi(1)=call_slope-rest_yf
            lo(2)=put_slope+rest_yf
        end do
        ! At time zero there was no pointwise maximum on the grid.
        lo=lo*yf
        hi=hi*yf
        do j=1,size(k)
            if (.not. eligible(j) .or. out(j)%status/=qf_no_convergence) cycle
            c=merge(1,2,side(j)==qf_call)
            x=s/k(j)
            px=out(j)%european+max(0._dp,k(j)*interp(x,grid,value(:,c),lo(c),hi(c),dx))
            ! Exercise now at actual spot only when the schedule permits.
            if (allow_now) px=max(px,max(0._dp,side(j)*(s-k(j))))
            out(j)=vg_bermudan_result(px,out(j)%european,px-out(j)%european,qf_ok,n)
        end do
    end function vg_rollback

    pure subroutine vg_cash_events(dividends,t,expiry_before_cash,times,amounts,status)
        type(cash_dividends), optional, intent(in) :: dividends
        real(dp), intent(in) :: t
        logical, optional, intent(in) :: expiry_before_cash
        real(dp), allocatable, intent(out) :: times(:),amounts(:)
        integer, intent(out) :: status
        real(dp), allocatable :: cash_tau(:)
        integer :: n
        call cash_event_grid(dividends,t,1._dp,cash_tau,amounts,status,times,allow_at_maturity=.true.)
        if (status/=qf_ok) return
        n=size(times)
        if (n==0) return
        if (times(n)==t) then
            if (.not. present(expiry_before_cash)) then
                status=qf_invalid
            else if (expiry_before_cash) then
                times=times(:n-1)
                amounts=amounts(:n-1)
            end if
        end if
    end subroutine vg_cash_events

    pure function vg_cash_rollback(side,s,k,times,rf,yields,model,allow_now,exercise,drops, &
        half_points,log_span,exercise_before_cash) result(out)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: s,k(:),times(:),rf(:),yields(:),drops(:)
        type(vg_parameters), intent(in) :: model
        logical, intent(in) :: allow_now,exercise(:)
        integer, optional, intent(in) :: half_points
        real(dp), optional, intent(in) :: log_span
        logical, optional, intent(in) :: exercise_before_cash
        type(vg_bermudan_result) :: out(size(k))
        type(vg_result), allocatable :: check(:),quote(:)
        real(dp), allocatable :: grid(:),strikes(:),levels(:,:,:),next(:),otm(:),kinks(:),zero(:,:),upper(:,:),dk(:)
        integer, allocatable :: rights(:),live(:)
        real(dp) :: span,dx,t,dt,df,yf,ff,last_dt,last_df,last_yf,s0,pre,post,price,euro,stock,carry
        integer :: m,n,last,at,j,i,c,h,st,nl
        logical :: before,deterministic
        out=invalid_result(qf_invalid)
        if (size(side)/=size(k) .or. size(k)==0 .or. size(k)>4096) return
        m=256
        span=3
        if (present(half_points)) m=half_points
        if (present(log_span)) span=log_span
        if (.not. ieee_is_finite(span)) return
        if (m<32 .or. m>1023 .or. span<.25_dp .or. span>5.5_dp) return
        before=.true.
        if (present(exercise_before_cash)) before=exercise_before_cash
        last=size(times)
        t=times(last)
        if (any(times(2:)-times(:last-1)<=16*epsilon(t)*t)) return
        check=variance_gamma_discount_strip(side,s,k,t,rf(last),yields(last),model)
        live=pack([(j,j=1,size(k))],check%status==qf_ok)
        do j=1,size(k)
            out(j)%status=check(j)%status
        end do
        nl=size(live)
        if (nl==0) return
        do at=1,last-1
            dt=times(at+1)-times(at)
            df=rf(at+1)/rf(at)
            yf=yields(at+1)/yields(at)
            if (max(abs(log(df)),abs(log(yf)))>dt+32*epsilon(1._dp)) then
                out(live)=invalid_result(qf_no_convergence)
                return
            end if
        end do
        deterministic=(model%nu==0 .and. model%sigma==0) .or. (model%sigma==0 .and. model%theta==0)
        if (deterministic) then
            do j=1,nl
                i=live(j)
                price=0
                if (allow_now) price=max(0._dp,side(i)*(s-k(i)))
                stock=s
                do at=2,last
                    carry=(yields(at)/yields(at-1))/(rf(at)/rf(at-1))
                    pre=stock*carry
                    stock=max(0._dp,pre-drops(at))
                    if (at<last .and. exercise(at)) then
                        post=merge(pre,stock,before)
                        price=max(price,rf(at)*max(0._dp,side(i)*(post-k(i))))
                    end if
                end do
                euro=rf(last)*max(0._dp,side(i)*(stock-k(i)))
                price=max(euro,price)
                out(i)=vg_bermudan_result(price,euro,price-euro,qf_ok,0)
            end do
            return
        end if

        live=pack(live,abs(log(s/k(live)))<=span .and. 1+sum(drops)/k(live)<exp(span))
        nl=size(live)
        out=invalid_result(qf_invalid)
        do j=1,size(k)
            if (check(j)%status/=qf_ok) out(j)%status=check(j)%status
        end do
        if (nl==0) return
        out(live)=invalid_result(qf_no_convergence)
        n=2*m+1
        if (2*int(n,int64)*n*nl*(last-1)>400000000_int64) return
        allocate(grid(n),strikes(2*n-1),levels(n,2,nl),next(n),otm(2*n-1),kinks(n),zero(2,nl),upper(2,nl), &
            dk(nl),rights(2*n-1),stat=st)
        if (st/=0) return
        dx=span/m
        grid=exp(real([(i,i=-m,m)],dp)*dx)
        strikes=exp(real([(i,i=1-n,n-1)],dp)*dx)
        do j=1,nl
            i=live(j)
            dk(j)=drops(last)/k(i)
            levels(:,1,j)=max(0._dp,side(i)*(max(0._dp,grid-dk(j))-1))
            levels(:,2,j)=levels(:,1,j)
            zero(:,j)=merge(1._dp,0._dp,side(i)==qf_put)
            upper(:,j)=merge(1._dp,0._dp,side(i)==qf_call)
        end do

        last_dt=-1
        last_df=-1
        last_yf=-1
        do at=last-1,1,-1
            dt=times(at+1)-times(at)
            df=rf(at+1)/rf(at)
            yf=yields(at+1)/yields(at)
            ff=yf/df
            if (abs(dt-last_dt)>8*epsilon(t)*t .or. abs(df-last_df)>8*epsilon(df)*df .or. &
                abs(yf-last_yf)>8*epsilon(yf)*yf) then
                rights=merge(qf_put,qf_call,strikes<=ff)
                quote=variance_gamma_discount_strip(rights,1._dp,strikes,dt,df,yf,model)
                if (any(quote%status/=qf_ok)) return
                otm=quote%price
                last_dt=dt
                last_df=df
                last_yf=yf
            end if
            do j=1,nl
                h=live(j)
                do c=1,2
                    ! At zero, the equity remains zero across all intervals.
                    s0=(levels(1,c,j)-zero(c,j))/grid(1)
                    call slope_changes(grid,levels(:,c,j),s0,upper(c,j),kinks)
                    do i=1,n
                        price=interp(ff*grid(i),grid,levels(:,c,j),s0,upper(c,j),dx)
                        next(i)=max(0._dp,df*price+grid(i)*dot_product(kinks,otm(n+1-i:2*n-i)))
                    end do
                    zero(c,j)=df*zero(c,j)
                    upper(c,j)=yf*upper(c,j)
                    if (drops(at)>0) then
                        ! Cash amount is normalized by this leg's strike.
                        ! The rollback produces a pre-drop value at each node.
                        dk(j)=drops(at)/k(h)
                        s0=(next(1)-zero(c,j))/grid(1)
                        do i=1,n
                            post=max(0._dp,grid(i)-dk(j))
                            levels(i,c,j)=interp(post,grid,next,s0,upper(c,j),dx)
                        end do
                    else
                        dk(j)=0
                        levels(:,c,j)=next
                    end if
                    if (c==2 .and. at>1 .and. exercise(at)) then
                        do i=1,n
                            post=merge(grid(i),max(0._dp,grid(i)-dk(j)),before)
                            levels(i,c,j)=max(levels(i,c,j),side(h)*(post-1))
                        end do
                        if (side(h)==qf_put) zero(c,j)=max(zero(c,j),1._dp)
                        if (side(h)==qf_call) upper(c,j)=max(upper(c,j),1._dp)
                    end if
                end do
            end do
        end do
        do j=1,nl
            i=live(j)
            post=s/k(i)
            s0=(levels(1,1,j)-zero(1,j))/grid(1)
            euro=k(i)*interp(post,grid,levels(:,1,j),s0,upper(1,j),dx)
            s0=(levels(1,2,j)-zero(2,j))/grid(1)
            price=max(euro,k(i)*interp(post,grid,levels(:,2,j),s0,upper(2,j),dx))
            if (allow_now) price=max(price,max(0._dp,side(i)*(s-k(i))))
            out(i)=vg_bermudan_result(price,euro,price-euro,qf_ok,n)
        end do
    end function vg_cash_rollback

    pure subroutine slope_changes(grid,value,lo,hi,kinks)
        real(dp), intent(in) :: grid(:),value(:),lo,hi
        real(dp), intent(out) :: kinks(:)
        real(dp) :: slopes(size(grid)-1)
        integer :: n
        n=size(grid)
        slopes=(value(2:)-value(:n-1))/(grid(2:)-grid(:n-1))
        kinks(1)=slopes(1)-lo
        kinks(2:n-1)=slopes(2:)-slopes(:n-2)
        kinks(n)=hi-slopes(n-1)
    end subroutine slope_changes

    pure real(dp) function interp(x,grid,value,lo,hi,dx) result(y)
        real(dp), intent(in) :: x,grid(:),value(:),lo,hi,dx
        integer :: n,i
        n=size(grid)
        if (x<=grid(1)) then
            y=value(1)+lo*(x-grid(1))
        else if (x>=grid(n)) then
            y=value(n)+hi*(x-grid(n))
        else
            i=max(1,min(n-1,(n+1)/2+floor(log(x)/dx)))
            y=value(i)+(value(i+1)-value(i))*(x-grid(i))/(grid(i+1)-grid(i))
        end if
    end function interp
end module qf_vg_bermudan
