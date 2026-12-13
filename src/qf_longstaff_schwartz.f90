! Targeted port of the rollback in QuantLib v1.41 longstaffschwartzpathpricer.hpp.
! Copyright (C) 2006 Klaus Spanderen
! Copyright (C) 2015 Peter Caspers
! Copyright (C) 2015 Thema Consulting SA
! See licenses/quantlib-longstaff-schwartz.txt.
module qf_longstaff_schwartz
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put
    use qf_exercise, only: exercise_schedule,exercise_event_grid
    use qf_cash, only: cash_dividends,cash_event_grid,merge_cash_decisions
    use qf_mc_random, only: counter_normal,mc_seed_limit
    use qf_payoff, only: payoff_at
    implicit none
    private
    integer(int64), parameter :: training_budget=16000000_int64,pricing_budget=40000000_int64

    type, public :: lsm_result
        real(dp) :: price,standard_error,ci_lower,ci_upper,early_exercise_fraction
        integer :: training_paths,pricing_paths,positive_payoff_paths,sparse_dates,reduced_rank_dates,status
    end type lsm_result
    type :: continuation_fit
        real(dp) :: scale=1._dp,center=0._dp,quadratic_mean=0._dp,quadratic_slope=0._dp
        real(dp) :: coefficient(0:2)=0._dp
        integer :: rank=0
    end type continuation_fit
    public :: lsm_bermudan_price
contains
    pure subroutine path_gbm(log_s,drift,diffusion,jumps,decisions,before,index,domain,seed,spots,valid)
        real(dp), intent(in) :: log_s,drift(:),diffusion(:),jumps(:)
        integer, intent(in) :: decisions(:)
        logical, intent(in) :: before
        integer(int64), intent(inout) :: index
        integer(int64), intent(in) :: domain,seed
        real(dp), intent(out) :: spots(:)
        logical, intent(out) :: valid
        integer :: i,j
        real(dp) :: x,s
        logical :: absorbed,after_cash
        x=log_s
        valid=.false.
        absorbed=.false.
        after_cash=.false.
        do i=1,size(drift)
            j=decisions(i)
            if (absorbed) then
                ! Still reserve this path's counter even after absorption.
                index=index+1
                if (j>0) spots(j)=0
                cycle
            end if
            x=x+drift(i)+diffusion(i)*counter_normal(index,domain,seed)
            index=index+1
            if (x>100._dp .or. (x< -100._dp .and. .not. after_cash)) return
            if (j==0 .and. jumps(i)==0._dp) cycle
            s=exp(x)
            if (j>0 .and. before) spots(j)=s
            if (jumps(i)>0._dp) then
                s=max(0._dp,s-jumps(i))
                absorbed=s==0._dp
                after_cash=.true.
                if (.not. absorbed) x=log(s)
            end if
            if (j>0 .and. .not. before) spots(j)=s
        end do
        valid=.true.
    end subroutine path_gbm

    pure subroutine deterministic_cash(s,carry,nodes,jumps,decisions,before,spots)
        real(dp), intent(in) :: s,carry,nodes(:),jumps(:)
        integer, intent(in) :: decisions(:)
        logical, intent(in) :: before
        real(dp), intent(out) :: spots(:)
        real(dp) :: stock,last
        integer :: i,j
        stock=s
        last=0
        do i=1,size(nodes)
            stock=stock*exp(carry*(nodes(i)-last))
            j=decisions(i)
            if (j>0 .and. before) spots(j)=stock
            stock=max(0._dp,stock-jumps(i))
            if (j>0 .and. .not. before) spots(j)=stock
            last=nodes(i)
        end do
    end subroutine deterministic_cash

    pure elemental logical function exercise_here(side,s,payoff,fit,positive_rate) result(take)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,payoff
        type(continuation_fit), intent(in) :: fit
        logical, intent(in) :: positive_rate
        take=.false.
        if (payoff<=0._dp) return
        if (s==0._dp) then
            ! An absorbed put is a certain strike payment. Exercise at
            ! the first opportunity only if discounting rewards doing so.
            take=side==qf_put .and. positive_rate
        else
            take=continuation(s,fit)<payoff
        end if
    end function exercise_here

    ! Orthogonalize the columns of 1, S/K, (S/K)**2. Rescaling the state by
    ! max(K,max(S_in_the_money)) spans the same polynomial space.
    pure function fit_itm(x,y,k) result(fit)
        real(dp), intent(in) :: x(:),y(:),k
        type(continuation_fit) :: fit
        real(dp) :: d(size(x)),c(size(x)),ss,cc,sn
        real(dp), parameter :: rtol=64*epsilon(1._dp)
        if (size(x)<3) return
        fit%scale=max(k,maxval(x))
        d=x/fit%scale
        fit%center=sum(d)/size(d)
        d=d-fit%center
        fit%coefficient(0)=sum(y)/size(y)
        fit%rank=1
        ss=dot_product(d,d)
        sn=real(size(d),dp)
        if (ss<=sn*rtol**2) return
        fit%coefficient(1)=dot_product(d,y-fit%coefficient(0))/ss
        fit%rank=2
        c=d*d
        fit%quadratic_mean=sum(c)/sn
        c=c-fit%quadratic_mean
        fit%quadratic_slope=dot_product(d,c)/ss
        c=c-fit%quadratic_slope*d
        cc=dot_product(c,c)
        if (cc<=sn*rtol**2) return
        fit%coefficient(2)=dot_product(c,y-fit%coefficient(0))/cc
        fit%rank=3
    end function fit_itm

    pure elemental function continuation(spot,fit) result(value)
        real(dp), intent(in) :: spot
        type(continuation_fit), intent(in) :: fit
        real(dp) :: value,z
        z=spot/fit%scale-fit%center
        value=fit%coefficient(0)
        if (fit%rank>=2) value=value+fit%coefficient(1)*z
        if (fit%rank>=3) value=value+fit%coefficient(2)*(z*(z-fit%quadratic_slope)-fit%quadratic_mean)
    end function continuation

    pure subroutine learn(side,k,spots,step_discount,allow_now,now_value,positive_rate,policy,exercise_now,sparse,reduced)
        integer, intent(in) :: side
        real(dp), intent(in) :: k,spots(:,:),step_discount(:),now_value
        logical, intent(in) :: allow_now,positive_rate
        type(continuation_fit), intent(out) :: policy(:)
        logical, intent(out) :: exercise_now
        integer, intent(out) :: sparse,reduced
        real(dp) :: value(size(spots,1)),payoff(size(spots,1)),x(size(spots,1)),y(size(spots,1))
        integer :: i,j,n
        value=payoff_at(side,spots(:,size(spots,2)),k)
        sparse=0
        reduced=0
        do i=size(policy),1,-1
            value=step_discount(i+1)*value
            payoff=payoff_at(side,spots(:,i),k)
            n=0
            do j=1,size(value)
                if (payoff(j)<=0._dp .or. spots(j,i)==0._dp) cycle
                n=n+1
                x(n)=spots(j,i)
                y(n)=value(j)
            end do
            policy(i)=fit_itm(x(:n),y(:n),k)
            if (n<3) then
                sparse=sparse+1
            else if (policy(i)%rank<3) then
                reduced=reduced+1
            end if
            do j=1,size(value)
                if (exercise_here(side,spots(j,i),payoff(j),policy(i),positive_rate)) value(j)=payoff(j)
            end do
        end do
        exercise_now=.false.
        if (allow_now) exercise_now=now_value>step_discount(1)*sum(value)/size(value)
    end subroutine learn

    pure elemental function invalid_result(status) result(out)
        integer, intent(in) :: status
        type(lsm_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=lsm_result(nan,nan,nan,nan,nan,0,0,0,0,0,status)
    end function invalid_result

    ! No schedule means exercise only at expiry. A supplied schedule lists
    ! *additional* times in years (expiry is always implicit).
    pure elemental function lsm_bermudan_price(side,s,k,t,r,q,vol,exercise,training_paths,pricing_paths,seed, &
        dividends,exercise_before_cash) &
        result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,vol
        type(exercise_schedule), intent(in), optional :: exercise
        integer, intent(in), optional :: training_paths,pricing_paths,seed
        type(cash_dividends), intent(in), optional :: dividends
        logical, intent(in), optional :: exercise_before_cash
        type(lsm_result) :: out
        real(dp), allocatable :: tau(:),forward_times(:),times(:),steps(:),drift(:),sig(:),disc(:), &
            step_disc(:),spots(:),training(:,:),cash_times(:),amounts(:),nodes(:),jumps(:),cash_tau(:)
        integer, allocatable :: decisions(:)
        type(continuation_fit), allocatable :: policy(:)
        real(dp) :: now_value,payoff,best,sample,mean,m2,d,stdev,log_s
        logical :: allow_now,exercise_now,valid,before
        integer :: n,m,nn,nt,np,i,j,chosen,status,early,positive,sparse,reduced
        integer(int64) :: base,index
        out=invalid_result(qf_invalid)
        if (side/=qf_call .and. side/=qf_put) return
        if (.not. all(ieee_is_finite([s,k,t,r,q,vol]))) return
        if (min(s,k)<1.e-12_dp .or. max(s,k)>1.e12_dp) return
        if (t<0._dp .or. t>1.e6_dp .or. vol<0._dp .or. vol>1.e6_dp) return
        if (abs(r)>1.e6_dp .or. abs(q)>1.e6_dp) return
        stdev=vol*sqrt(t)
        if (max(abs(r*t),abs(q*t))>30._dp .or. stdev>4._dp) return
        nt=32768
        np=131072
        base=42
        if (present(training_paths)) nt=training_paths
        if (present(pricing_paths)) np=pricing_paths
        if (present(seed)) base=int(seed,int64)
        if (min(nt,np)<2 .or. max(nt,np)>2000000 .or. base<0 .or. base>=mc_seed_limit) return
        allow_now=.false.
        m=0
        if (present(exercise)) then
            call exercise_event_grid(exercise,t,tau,status,forward_times)
            if (status/=qf_ok) return
            m=size(tau)
            if (m>0) allow_now=forward_times(1)==0._dp
        end if
        before=.false.
        if (present(exercise_before_cash)) before=exercise_before_cash
        call cash_event_grid(dividends,t,1._dp,cash_tau,amounts,status,cash_times)
        if (status/=qf_ok) return
        n=m+1
        if (allow_now) n=n-1
        allocate(times(n),disc(n),step_disc(n),spots(n),policy(n-1),stat=status)
        if (status/=0) then
            out=invalid_result(qf_no_convergence)
            return
        end if
        if (n>1) times(:n-1)=forward_times(m-n+2:m)
        times(n)=t
        call merge_cash_decisions(times,cash_times,amounts,nodes,jumps,decisions)
        nn=size(nodes)
        allocate(steps(nn),drift(nn),sig(nn),stat=status)
        if (status/=0) then
            out=invalid_result(qf_no_convergence)
            return
        end if
        steps(1)=nodes(1)
        steps(2:)=nodes(2:)-nodes(:nn-1)
        step_disc(1)=exp(-r*times(1))
        step_disc(2:)=exp(-r*(times(2:)-times(:n-1)))
        disc=exp(-r*times)
        log_s=log(s)
        now_value=payoff_at(side,s,k)
        if (vol==0._dp .or. t==0._dp) then
            best=0._dp
            chosen=n
            if (size(amounts)>0) then
                call deterministic_cash(s,r-q,nodes,jumps,decisions,before,spots)
            else
                spots=s*exp((r-q)*times)
            end if
            do i=n,1,-1
                payoff=payoff_at(side,spots(i),k)*disc(i)
                if (payoff>best) then
                    best=payoff
                    chosen=i
                end if
            end do
            if (allow_now .and. now_value>best) then
                chosen=0
                best=now_value
            end if
            out=lsm_result(best,0._dp,best,best,merge(1._dp,0._dp,chosen<n),0,0,0,0,0,qf_ok)
            return
        end if
        ! Bound pricing work and the stored training panel.
        if (int(nn,int64)*np>pricing_budget) return
        drift=(r-q)*steps-0.5_dp*(vol*sqrt(steps))**2
        sig=vol*sqrt(steps)
        exercise_now=.false.
        sparse=0
        reduced=0
        out=invalid_result(qf_no_convergence)
        if (n>1 .or. allow_now) then
            if (int(n,int64)*nt>training_budget .or. int(nn,int64)*nt>pricing_budget) then
                out=invalid_result(qf_invalid)
                return
            end if
            allocate(training(nt,n),stat=status)
            if (status/=0) return
            index=0
            do j=1,nt
                call path_gbm(log_s,drift,sig,jumps,decisions,before,index,0_int64,base,spots,valid)
                if (.not. valid) return
                training(j,:)=spots
            end do
            call learn(side,k,training,step_disc,allow_now,now_value,r>0._dp,policy,exercise_now,sparse,reduced)
            deallocate(training)
        else
            nt=0
        end if
        if (exercise_now) then
            out=lsm_result(now_value,0._dp,now_value,now_value,1._dp,nt,0,0,sparse,reduced,qf_ok)
            return
        end if
        early=0
        positive=0
        mean=0._dp
        m2=0._dp
        index=0
        do j=1,np
            call path_gbm(log_s,drift,sig,jumps,decisions,before,index,1_int64,base,spots,valid)
            if (.not. valid) return
            i=1
            do while (i<n)
                payoff=payoff_at(side,spots(i),k)
                if (exercise_here(side,spots(i),payoff,policy(i),r>0._dp)) exit
                i=i+1
            end do
            if (i<n) early=early+1
            sample=disc(i)*payoff_at(side,spots(i),k)
            if (sample>0._dp) positive=positive+1
            d=sample-mean
            mean=mean+d/real(j,dp)
            m2=m2+d*(sample-mean)
        end do
        stdev=sqrt(max(0._dp,m2)/real(np-1,dp)/real(np,dp))
        out=lsm_result(mean,stdev,max(0._dp,mean-1.96_dp*stdev),mean+1.96_dp*stdev,real(early,dp)/np, &
            nt,np,positive,sparse,reduced,qf_ok)
    end function lsm_bermudan_price
end module qf_longstaff_schwartz
