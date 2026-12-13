! Native qf-equity extension: exact Gaussian Hull-White steps and held-out exercise policies.
module qf_bsm_hw_bermudan
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,qf_no_convergence,black_price
    use qf_bsm_hull_white, only: bsm_hw_parameters,bsm_hw_result,bsm_hw_price,bsm_hw_discount_price,kernel_moments
    use qf_exercise, only: exercise_schedule,exercise_event_grid
    use qf_heston_lsm, only: heston_continuation_fit,fit_heston_continuation,heston_continuation
    use qf_mc_random, only: counter_pair,counter_normal,mc_seed_limit
    implicit none
    private
    type, public :: hw_bermudan_result
        real(dp) :: price,european,standard_error,early_fraction
        integer :: status,pricing_paths
    end type
    type :: step_law
        real(dp) :: decay,b,h,phi_int,x_sd,j1,j2
    end type
    type :: continuation_law
        real(dp) :: b,log_df,dividend_discount,stddev
    end type
    public :: bsm_hw_bermudan,bsm_hw_bermudan_strip,bsm_hw_conditional_european
contains
    pure function bsm_hw_bermudan(side,s,k,t,r,q,model,exercise,training_paths,pricing_paths,seed,discounts) result(out)
        integer, intent(in) :: side,training_paths,pricing_paths
        real(dp), intent(in) :: s,k,t,r,q
        type(bsm_hw_parameters), intent(in) :: model
        type(exercise_schedule), intent(in) :: exercise
        integer(int64), intent(in) :: seed
        real(dp), intent(in), optional :: discounts(:)
        type(hw_bermudan_result) :: out,v(1)
        v=bsm_hw_bermudan_strip([side],s,[k],t,r,q,model,exercise,training_paths,pricing_paths,seed,discounts)
        out=v(1)
    end function bsm_hw_bermudan

    pure function bsm_hw_bermudan_strip(side,s,k,t,r,q,model,exercise,training_paths,pricing_paths,seed, &
                                         discounts) result(out)
        integer, intent(in) :: side(:),training_paths,pricing_paths
        real(dp), intent(in) :: s,k(:),t,r,q
        type(bsm_hw_parameters), intent(in) :: model
        type(exercise_schedule), intent(in) :: exercise
        integer(int64), intent(in) :: seed
        ! Optional exact initial discount factors at positive early dates,
        ! followed by expiry. The valuation-date factor is implicitly one.
        ! When supplied the flat rate r is unused.
        real(dp), intent(in), optional :: discounts(:)
        type(hw_bermudan_result) :: out(size(k))
        type(bsm_hw_result) :: eu(size(k))
        type(step_law), allocatable :: law(:)
        type(continuation_law), allocatable :: post(:)
        type(heston_continuation_fit), allocatable :: policy(:,:)
        real(dp), allocatable :: dates(:),tau(:),st(:,:),xt(:,:),ld(:,:),gap(:),premium(:),target(:)
        real(dp) :: path_s(256),path_x(256),path_ld(256),gap_local,prev,h,pv,nan,mean(size(k)),m2(size(k)),delta,rf,prev_df
        logical, allocatable :: candidates(:)
        logical :: zero_date,valid(size(k)),take,ok,take_zero(size(k))
        integer :: j,i,l,n,stat,early(size(k)),fits,nc
        integer(int64) :: work
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=hw_bermudan_result(nan,nan,nan,nan,qf_invalid,0)
        nc=size(k)
        if (nc<1 .or. nc>256 .or. size(side)/=nc .or. seed<0 .or. seed>=mc_seed_limit) return
        if (training_paths<0 .or. training_paths>2000000 .or. pricing_paths<2 .or. pricing_paths>2000000) return
        if (.not.ieee_is_finite(t).or..not.ieee_is_finite(q)) return
        if (t<1.e-6_dp .or. t>30 .or. abs(q)>2) return
        if (.not.all(ieee_is_finite([model%rate_vol,model%equity_vol]))) return
        if (model%rate_vol>.25_dp .or. model%equity_vol>2) return
        call exercise_event_grid(exercise,t,tau,stat,dates)
        if (stat/=qf_ok) return
        zero_date=any(dates==0)
        dates=pack(dates,dates>0)
        n=size(dates)
        if (n>256) return
        rf=r
        if (present(discounts)) then
            if (size(discounts)/=n+1) return
            if (.not.all(ieee_is_finite(discounts))) return
            if (minval(discounts)<1.e-30_dp.or.maxval(discounts)>1.e30_dp) return
            rf=0
            eu=bsm_hw_discount_price(side,s,k,t,discounts(n+1),exp(-q*t),model)
        else
            eu=bsm_hw_price(side,s,k,t,r,q,model)
        end if
        valid=eu%status==qf_ok
        if (.not.any(valid)) return
        if (n==0) then
            do j=1,nc
                if (.not. valid(j)) cycle
                pv=eu(j)%price
                if (zero_date) pv=max(pv,max(0._dp,side(j)*(s-k(j))))
                out(j)=hw_bermudan_result(pv,eu(j)%price,0._dp,merge(1._dp,0._dp,pv>eu(j)%price),qf_ok,0)
            end do
            return
        end if
        if ((n>1 .or. zero_date) .and. training_paths<32) return
        work=int(n,int64)*(pricing_paths+training_paths)
        if (work>8000000_int64 .or. work*nc>240000000_int64) return
        allocate(law(n),post(n),policy(max(0,n-1),nc))
        prev=0
        prev_df=1
        do i=1,n
            h=dates(i)-prev
            if (min(h,t-dates(i))<1.e-8_dp) return
            call prepare_step(prev,dates(i),rf,model,law(i))
            call prepare_cont(dates(i),t,rf,q,model,post(i))
            if (present(discounts)) then
                law(i)%phi_int=law(i)%phi_int+log(prev_df/discounts(i))
                post(i)%log_df=post(i)%log_df+log(discounts(n+1)/discounts(i))
                prev_df=discounts(i)
            end if
            prev=dates(i)
        end do
        take_zero=.false.
        if (n>1 .or. zero_date) then
            allocate(st(n,training_paths),xt(n,training_paths),ld(n,training_paths),gap(training_paths), &
                premium(training_paths),target(training_paths),candidates(training_paths),stat=stat)
            if (stat/=0) return
            do l=1,training_paths
                call exact_path(s,q,model,law,seed,int(l-1,int64),training_paths,31_int64,st(:,l),xt(:,l),ld(:,l),ok)
                if (.not. ok) then
                    where (valid) out%status=qf_no_convergence
                    return
                end if
            end do
            do j=1,nc
                if (.not. valid(j)) cycle
                premium=0
                do i=n,1,-1
                    gap=exercise_gap(side(j),st(i,:),xt(i,:),k(j),post(i))
                    if (.not. all(ieee_is_finite(gap))) then
                        where (valid) out%status=qf_no_convergence
                        return
                    end if
                    candidates=gap>0
                    if (i<n) then
                        target=premium*exp(-ld(i,:))
                        fits=count(candidates)
                        if (fits>=6) policy(i,j)=fit_heston_continuation(pack(st(i,:),candidates), &
                            pack(exp(xt(i,:)),candidates),pack(target,candidates))
                        ! exp(x) is a smooth positive encoding of the signed rate factor.
                        candidates=candidates .and. gap>max(0._dp,heston_continuation(st(i,:),exp(xt(i,:)),policy(i,j)))
                    end if
                    where (candidates) premium=exp(ld(i,:))*gap
                end do
                if (zero_date) take_zero(j)=side(j)*(s-k(j))>eu(j)%price+sum(premium)/training_paths
            end do
        end if
        mean=0
        m2=0
        early=0
        do l=1,pricing_paths
            call exact_path(s,q,model,law,seed,int(l-1,int64),pricing_paths,33_int64, &
                path_s(:n),path_x(:n),path_ld(:n),ok)
            if (.not. ok) then
                where (valid) out%status=qf_no_convergence
                return
            end if
            do j=1,nc
                if (.not. valid(j) .or. take_zero(j)) cycle
                pv=0
                do i=1,n
                    gap_local=exercise_gap(side(j),path_s(i),path_x(i),k(j),post(i))
                    if (.not. ieee_is_finite(gap_local)) then
                        where (valid) out%status=qf_no_convergence
                        return
                    end if
                    if (gap_local<=0) cycle
                    take=.true.
                    if (i<n) take=gap_local>max(0._dp,heston_continuation(path_s(i),exp(path_x(i)),policy(i,j)))
                    if (.not. take) cycle
                    pv=exp(path_ld(i))*gap_local
                    early(j)=early(j)+1
                    exit
                end do
                delta=pv-mean(j)
                mean(j)=mean(j)+delta/l
                m2(j)=m2(j)+delta*(pv-mean(j))
            end do
        end do
        do j=1,nc
            if (.not. valid(j)) cycle
            pv=eu(j)%price+mean(j)
            out(j)=hw_bermudan_result(pv,eu(j)%price,sqrt(max(0._dp,m2(j))/(real(pricing_paths,dp)*(pricing_paths-1))), &
                real(early(j),dp)/pricing_paths,qf_ok,pricing_paths)
            if (take_zero(j)) then
                out(j)%price=side(j)*(s-k(j))
                out(j)%early_fraction=1
                out(j)%standard_error=0
            end if
        end do
    end function bsm_hw_bermudan_strip

    pure elemental function bsm_hw_conditional_european(side,s,k,now,t,r,q,model,short_rate) result(value)
        ! The public rate input is r_now, not the centered OU factor.
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,now,t,r,q,short_rate
        type(bsm_hw_parameters), intent(in) :: model
        type(bsm_hw_result) :: value
        type(continuation_law) :: p
        real(dp) :: x,df,nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        value=bsm_hw_result(nan,nan,nan,nan,nan,nan,nan,qf_invalid)
        if (.not. all(ieee_is_finite([now,t,short_rate]))) return
        if (now<0 .or. t<now .or. t>50 .or. abs(short_rate)>10) return
        value=bsm_hw_price(side,s,k,t-now,r,q,model)
        if (value%status/=qf_ok) return
        call prepare_cont(now,t,r,q,model,p)
        x=short_rate-r-.5_dp*(model%rate_vol*bond_kernel(model%mean_reversion,now))**2
        df=p%log_df-p%b*x
        if (abs(df)>log(1.e60_dp)) then
            value=bsm_hw_result(nan,nan,nan,nan,nan,nan,nan,qf_no_convergence)
            return
        end if
        value=bsm_hw_discount_price(side,s,k,t-now,exp(df),p%dividend_discount,model)
    end function bsm_hw_conditional_european

    pure elemental real(dp) function bond_kernel(a,h) result(b)
        real(dp), intent(in) :: a,h
        real(dp) :: x
        x=a*h
        if (x<1.e-3_dp) then
            b=h*(1-x*(.5_dp-x*(1._dp/6-x*(1._dp/24-x*(1._dp/120-x/720)))))
        else
            b=(1-exp(-x))/a
        end if
    end function bond_kernel

    pure elemental real(dp) function integrated_variance(a,h) result(v)
        real(dp), intent(in) :: a,h
        real(dp) :: first,second
        call kernel_moments(a*h,first,second)
        v=h**3*second
    end function integrated_variance

    pure elemental subroutine prepare_step(from,to,r,model,out)
        real(dp), intent(in) :: from,to,r
        type(bsm_hw_parameters), intent(in) :: model
        type(step_law), intent(out) :: out
        real(dp) :: a,c,v,h
        h=to-from
        a=model%mean_reversion
        out%h=h
        out%decay=exp(-a*h)
        out%b=bond_kernel(a,h)
        out%x_sd=sqrt(bond_kernel(2*a,h))
        v=integrated_variance(a,h)
        c=.5_dp*out%b**2
        out%j1=c/out%x_sd
        out%j2=sqrt(max(0._dp,v-out%j1**2))
        out%phi_int=r*h+.5_dp*model%rate_vol**2*(integrated_variance(a,to)-integrated_variance(a,from))
    end subroutine prepare_step

    pure elemental subroutine prepare_cont(now,t,r,q,model,out)
        real(dp), intent(in) :: now,t,r,q
        type(bsm_hw_parameters), intent(in) :: model
        type(continuation_law), intent(out) :: out
        real(dp) :: h,a,v,m1,m2,eta,w,rho
        h=t-now
        a=model%mean_reversion
        out%b=bond_kernel(a,h)
        out%log_df=-r*h-.5_dp*model%rate_vol**2* &
            (integrated_variance(a,t)-integrated_variance(a,now)-integrated_variance(a,h))
        out%dividend_discount=exp(-q*h)
        call kernel_moments(a*h,m1,m2)
        eta=model%equity_vol
        w=model%rate_vol*h
        rho=model%correlation
        v=(eta+rho*w*m1)**2+w*w*(max(0._dp,m2-m1*m1)+(1-rho*rho)*m1*m1)
        out%stddev=sqrt(h*v)
    end subroutine prepare_cont

    pure elemental real(dp) function exercise_gap(side,s,x,k,p) result(g)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,x,k
        type(continuation_law), intent(in) :: p
        real(dp) :: d
        d=p%log_df-p%b*x
        if (abs(d)>220 .or. abs(log(s)+log(p%dividend_discount)-d)>220) then
            g=ieee_value(0._dp,ieee_quiet_nan)
            return
        end if
        d=exp(d)
        g=max(0._dp,side*(s-k))-black_price(side,s*p%dividend_discount/d,k,d,p%stddev)
    end function exercise_gap

    pure subroutine exact_path(s,q,model,law,seed,path,stride,domain,sp,xx,logdisc,ok)
        real(dp), intent(in) :: s,q
        type(bsm_hw_parameters), intent(in) :: model
        type(step_law), intent(in) :: law(:)
        integer(int64), intent(in) :: seed,path,domain
        integer, intent(in) :: stride
        real(dp), intent(out) :: sp(:),xx(:),logdisc(:)
        logical, intent(out) :: ok
        integer(int64) :: counter
        real(dp) :: logs,x,ld,z1,z2,z3,ou,integ,jrate,dw,eta,res,rho
        integer :: i
        logs=log(s)
        x=0
        ld=0
        eta=model%equity_vol
        rho=model%correlation
        res=sqrt(max(0._dp,1-rho*rho))
        ok=.false.
        do i=1,size(law)
            counter=path+int(i-1,int64)*stride
            call counter_pair(counter,domain,seed,z1,z2)
            z3=counter_normal(counter,domain+1,seed)
            ou=law(i)%x_sd*z1
            integ=law(i)%j1*z1+law(i)%j2*z2
            ! Unit-rate kernels satisfy exp(-a*u) + a*B(u) = 1.
            dw=rho*(ou+model%mean_reversion*integ)+res*sqrt(law(i)%h)*z3
            jrate=law(i)%phi_int+law(i)%b*x+model%rate_vol*integ
            logs=logs+jrate-(q+.5_dp*eta**2)*law(i)%h+eta*dw
            x=law(i)%decay*x+model%rate_vol*ou
            ld=ld-jrate
            if (max(abs(logs),abs(ld))>120 .or. abs(x)>20) return
            sp(i)=exp(logs)
            xx(i)=x
            logdisc(i)=ld
        end do
        ok=.true.
    end subroutine exact_path
end module qf_bsm_hw_bermudan
