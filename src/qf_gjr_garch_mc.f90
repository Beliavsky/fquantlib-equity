! Discrete GJR-GARCH pricing by shared-path conditional Monte Carlo.
module qf_gjr_garch_mc
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_no_convergence, black_price
    use qf_gjr_garch, only: gjr_garch_parameters
    use qf_mc_random, only: counter_pair, mc_seed_limit
    use qf_heston_lsm, only: heston_continuation_fit, fit_heston_continuation, exercise_heston, heston_fit_rank
    implicit none
    private
    integer, parameter :: max_steps = 2520, max_pairs = 1000000, counters_per_pair = max_steps/2
    integer(int64), parameter :: domain = 31_int64, work_limit = 100000000_int64

    type, public :: gjr_garch_mc_result
        real(dp) :: price, standard_error
        integer :: pairs, status
    end type
    type, public :: gjr_garch_bermudan_result
        real(dp) :: price, standard_error, european, premium, premium_se, early_exercise_fraction
        integer :: pairs, training_pairs, fit_rank, status
    end type
    public :: gjr_garch_mc_strip, gjr_garch_mc_european, gjr_garch_bermudan_strip
contains
    pure elemental function gjr_garch_mc_european(side, spot, strike, df, yield_df, steps, model, pairs, seed) result(out)
        integer, intent(in) :: side, steps
        real(dp), intent(in) :: spot, strike, df, yield_df
        type(gjr_garch_parameters), intent(in) :: model
        integer, intent(in), optional :: pairs
        integer(int64), intent(in), optional :: seed
        type(gjr_garch_mc_result) :: out, one(1)
        one = gjr_garch_mc_strip([side],spot,[strike],df,yield_df,steps,model,pairs,seed)
        out = one(1)
    end function

    pure function gjr_garch_mc_strip(side, spot, strike, df, yield_df, steps, model, pairs, seed) result(out)
        integer, intent(in) :: side(:), steps
        real(dp), intent(in) :: spot, strike(:), df, yield_df
        type(gjr_garch_parameters), intent(in) :: model
        integer, intent(in), optional :: pairs
        integer(int64), intent(in), optional :: seed
        type(gjr_garch_mc_result) :: out(size(strike))
        real(dp) :: nan, h0, w, a, b, g, lambda, f0, logf, v, var, vol(2), x(2), h(2), f(2), z1, z2
        real(dp), allocatable :: mean(:), m2(:), sample(:), delta(:)
        integer :: i, j, n, nk
        integer(int64) :: key, index
        nan = ieee_value(0._dp,ieee_quiet_nan)
        out = gjr_garch_mc_result(nan,nan,0,qf_invalid)
        nk = size(strike)
        if (nk == 0 .or. nk /= size(side)) return
        if (any(side /= qf_call .and. side /= qf_put)) return
        if (.not. all(ieee_is_finite([spot,df,yield_df])) .or. .not. all(ieee_is_finite(strike))) return
        if (min(spot,df,yield_df)<1.e-30_dp.or.max(spot,df,yield_df)>1.e30_dp) return
        if (any(strike<1.e-30_dp.or.strike>1.e30_dp)) return
        if (steps < 0 .or. steps > max_steps) return
        n = 65536
        key = 42_int64
        if (present(pairs)) n = pairs
        if (present(seed)) key = seed
        if (n < 2 .or. n > max_pairs .or. key < 0 .or. key >= mc_seed_limit) return

        h0 = model%initial_variance
        w = model%omega
        a = model%alpha
        b = model%beta
        g = model%gamma
        lambda = model%lambda
        if (.not. all(ieee_is_finite([h0,w,a,b,g,lambda]))) return
        if (min(h0,w,a,b) < 0 .or. max(h0,w,a,b,abs(g)) > 1 .or. a+g < 0 .or. abs(lambda) > 5) return
        f0 = spot*yield_df/df
        if (steps <= 1 .or. (a == 0 .and. g == 0) .or. (h0 == 0 .and. w == 0)) then
            v = h0
            var = 0
            do j = 1,steps
                var = var + v
                v = w + b*v
            end do
            out%status = qf_no_convergence
            if (var > 32._dp**2) return
            out%price = black_price(side,f0,strike,df,sqrt(var))
            out%standard_error = 0
            out%status = qf_ok
            return
        end if
        if (int(n,int64)*(int(steps,int64)+2_int64*nk) > work_limit) return

        allocate(mean(nk),m2(nk),sample(nk),delta(nk))
        mean = 0
        m2 = 0
        logf = log(f0)
        out%status = qf_no_convergence
        do i = 1,n
            index = int(i-1,int64)*counters_per_pair
            x = 0
            h = h0
            ! Reserve counter space per pair, independent of requested steps or pair count.
            do j = 1,steps-1,2
                call counter_pair(index,domain,key,z1,z2)
                index = index+1
                call advance_pair(x,h,z1,w,a,b,g,lambda)
                if (maxval(h) > 32._dp**2) return
                if (j+1 < steps) then
                    call advance_pair(x,h,z2,w,a,b,g,lambda)
                    if (maxval(h) > 32._dp**2) return
                end if
            end do
            ! Conditioning integrates the last shock without approximating the variance recursion.
            if (maxval(abs(logf+x)) > 220._dp) return
            f = exp(logf+x)
            vol = sqrt(h)
            sample = 0.5_dp*(black_price(side,f(1),strike,df,vol(1))+black_price(side,f(2),strike,df,vol(2)))
            delta = sample-mean
            mean = mean+delta/i
            m2 = m2+delta*(sample-mean)
        end do
        out%price = mean
        out%standard_error = sqrt(max(0._dp,m2)/(real(n,dp)*(n-1)))
        out%pairs = n
        out%status = qf_ok
    end function

    ! One early decision after exercise_step, followed by final expiry.
    ! Fit and evaluate on independent streams unless continuation is known exactly.
    pure function gjr_garch_bermudan_strip(side,spot,strike,df,yield_df,steps,exercise_step,model, &
        pairs,seed,training_pairs) result(out)
        integer, intent(in) :: side(:), steps, exercise_step
        real(dp), intent(in) :: spot,strike(:),df,yield_df
        type(gjr_garch_parameters), intent(in) :: model
        integer, intent(in), optional :: pairs,training_pairs
        integer(int64), intent(in), optional :: seed
        type(gjr_garch_bermudan_result) :: out(size(strike))
        type(gjr_garch_mc_result) :: euro(size(strike))
        type(heston_continuation_fit) :: fit(size(strike))
        integer :: n, nt, nk, i, j, count_itm, end_step
        integer(int64) :: key
        real(dp) :: nan, ex_df, log_se, log_fe, fraction, v_future, v_step, se(2), he(2), f(2), v(2)
        real(dp) :: eu(2), ex(2), gain(2), obs(4), d(4), sd(4)
        real(dp), allocatable :: xtrain(:), htrain(:), ftrain(:), vtrain(:), xs(:), hs(:), ys(:), mean(:,:), m2(:,:)
        logical :: known, ok, take(2), never_call

        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=gjr_garch_bermudan_result(nan,nan,nan,nan,nan,nan,0,0,0,qf_invalid)
        nk=size(strike)
        if (nk==0.or.nk/=size(side)) return
        if (any(side/=qf_call.and.side/=qf_put)) return
        if (.not.ieee_is_finite(spot)) return
        if (.not.ieee_is_finite(df)) return
        if (.not.ieee_is_finite(yield_df)) return
        do j=1,nk
            if (.not.ieee_is_finite(strike(j))) return
        end do
        if (min(spot,df,yield_df)<1.e-30_dp.or.max(spot,df,yield_df)>1.e30_dp) return
        if (any(strike<1.e-30_dp.or.strike>1.e30_dp)) return
        if (steps<0.or.steps>max_steps.or.exercise_step>steps.or.exercise_step<0) return
        if (exercise_step==0.and.steps/=0) return
        if (exercise_step==steps) then
            euro=gjr_garch_mc_strip(side,spot,strike,df,yield_df,steps,model,pairs,seed)
            out%status=euro%status
            if (any(euro%status/=qf_ok)) return
            out%price=euro%price
            out%standard_error=euro%standard_error
            out%european=euro%price
            out%premium=0
            out%premium_se=0
            out%early_exercise_fraction=0
            out%pairs=euro%pairs
            return
        end if
        n=65536
        nt=32768
        key=42_int64
        if (present(pairs)) n=pairs
        if (present(training_pairs)) nt=training_pairs
        if (present(seed)) key=seed
        if (n<2.or.n>max_pairs.or.key<0.or.key>=mc_seed_limit.or.nt<8.or.nt>max_pairs) return
        if (.not.valid_bermudan_model(model)) return
        known=exercise_step==steps-1
        end_step=steps-1
        v_future=-1
        if ((model%alpha==0.and.model%gamma==0).or.(model%initial_variance==0.and.model%omega==0)) then
            known=.true.
            end_step=exercise_step
            v_step=model%initial_variance
            v_future=0
            do j=1,steps
                if (j>exercise_step) v_future=v_future+v_step
                v_step=model%omega+model%beta*v_step
            end do
            if (v_future>32._dp**2) return
        end if
        if (known) nt=0
        if ((int(n,int64)+nt)*(int(steps,int64)+2_int64*nk)>work_limit) return
        fraction=real(exercise_step,dp)/steps
        ex_df=exp(fraction*log(df))
        log_se=log(spot)+fraction*(log(yield_df)-log(df))
        log_fe=log(spot)+log(yield_df)-log(df)
        never_call=yield_df==1._dp.and.df<=1._dp
        out%status=qf_no_convergence
        if (.not.known) then
            allocate(xtrain(2*nt),htrain(2*nt),ftrain(2*nt),vtrain(2*nt),xs(2*nt),hs(2*nt),ys(2*nt))
            do i=1,nt
                call exercise_path(i,32_int64,key,exercise_step,end_step,model,log_se,log_fe,v_future,se,he,f,v,ok)
                if (.not.ok) return
                xtrain(2*i-1:2*i)=se
                htrain(2*i-1:2*i)=he
                ftrain(2*i-1:2*i)=f
                vtrain(2*i-1:2*i)=v
            end do
            do j=1,nk
                if (never_call.and.side(j)==qf_call) cycle
                count_itm=0
                do i=1,2*nt
                    if (side(j)*(xtrain(i)-strike(j))<=0) cycle
                    count_itm=count_itm+1
                    xs(count_itm)=xtrain(i)
                    hs(count_itm)=htrain(i)
                    ys(count_itm)=black_price(side(j),ftrain(i),strike(j),df,vtrain(i))
                end do
                if (count_itm>=6) fit(j)=fit_heston_continuation(xs(:count_itm),hs(:count_itm),ys(:count_itm))
            end do
        end if

        allocate(mean(4,nk),m2(4,nk))
        mean=0
        m2=0
        do i=1,n
            ! Share the European engine's pricing shocks (also for the premium).
            call exercise_path(i,domain,key,exercise_step,end_step,model,log_se,log_fe,v_future,se,he,f,v,ok)
            if (.not.ok) return
            do j=1,nk
                eu=black_price(side(j),f,strike(j),df,v)
                ex=ex_df*max(0._dp,side(j)*(se-strike(j)))
                if (known) then
                    take=ex>eu
                else
                    take=exercise_heston(se,he,ex,fit(j))
                end if
                if (never_call.and.side(j)==qf_call) take=.false.
                gain=merge(ex-eu,0._dp,take)
                obs=[sum(eu+gain)/2,sum(eu)/2,sum(gain)/2,real(count(take),dp)/2]
                d=obs-mean(:,j)
                mean(:,j)=mean(:,j)+d/i
                m2(:,j)=m2(:,j)+d*(obs-mean(:,j))
            end do
        end do
        do j=1,nk
            sd=sqrt(max(0._dp,m2(:,j))/(real(n,dp)*(n-1)))
            out(j)=gjr_garch_bermudan_result(mean(1,j),sd(1),mean(2,j),mean(3,j),sd(3),mean(4,j), &
                n,nt,heston_fit_rank(fit(j)),qf_ok)
        end do
    end function gjr_garch_bermudan_strip

    pure elemental function valid_bermudan_model(p) result(ok)
        type(gjr_garch_parameters), intent(in) :: p
        logical :: ok
        ok=.false.
        if (.not.all(ieee_is_finite([p%initial_variance,p%omega,p%alpha,p%beta,p%gamma,p%lambda]))) return
        if (min(p%initial_variance,p%omega,p%alpha,p%beta)<0) return
        if (max(p%initial_variance,p%omega,p%alpha,p%beta,abs(p%gamma))>1) return
        ok=p%alpha+p%gamma>=0.and.abs(p%lambda)<=5
    end function valid_bermudan_model

    pure subroutine exercise_path(pair,rng_domain,key,exercise_step,end_step,p,log_se,log_fe,v_future,se,he,f,v,ok)
        integer, intent(in) :: pair,exercise_step,end_step
        integer(int64), intent(in) :: rng_domain,key
        type(gjr_garch_parameters), intent(in) :: p
        real(dp), intent(in) :: log_se,log_fe,v_future
        real(dp), intent(out) :: se(2),he(2),f(2),v(2)
        logical, intent(out) :: ok
        real(dp) :: x(2),h(2),z1,z2
        integer(int64) :: index
        integer :: j
        ok=.false.
        x=0
        h=p%initial_variance
        index=int(pair-1,int64)*counters_per_pair
        do j=1,end_step
            if (mod(j,2)==1) then
                call counter_pair(index,rng_domain,key,z1,z2)
                index=index+1
            else
                z1=z2
            end if
            call advance_pair(x,h,z1,p%omega,p%alpha,p%beta,p%gamma,p%lambda)
            if (maxval(h)>32._dp**2) return
            if (j/=exercise_step) cycle
            if (maxval(abs(log_se+x))>130._dp) return
            se=exp(log_se+x)
            he=h
        end do
        if (maxval(abs(log_fe+x))>220._dp) return
        f=exp(log_fe+x)
        v=sqrt(h)
        if (v_future>=0) v=sqrt(v_future)
        ok=.true.
    end subroutine exercise_path

    pure subroutine advance_pair(x,h,z,w,a,b,g,lambda)
        real(dp), intent(inout) :: x(2), h(2)
        real(dp), intent(in) :: z,w,a,b,g,lambda
        real(dp) :: shocks(2), innovations(2), coef(2)
        shocks = [z,-z]
        x = x - h/2 + sqrt(h)*shocks
        innovations = shocks-lambda
        coef = merge(a+g,a,innovations<0)
        h = w+(b+coef*innovations**2)*h
    end subroutine
end module qf_gjr_garch_mc
