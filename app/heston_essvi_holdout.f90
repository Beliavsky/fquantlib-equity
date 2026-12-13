! Validation harness: receives only training prices and the held-out strikes, never their quotes.
program heston_essvi_holdout
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,black_price
    use qf_heston, only: heston_parameters,heston_result,heston_price_strip,bates_jumps,bates_price_strip
    use qf_heston_calibration, only: heston_price_slice,heston_fit_result,fit_heston_prices,bates_fit_result,fit_bates_prices
    use qf_ssvi, only: fit_essvi_prices,essvi_fit_result,evaluate_essvi,ssvi_price
    implicit none
    type(heston_parameters), parameter :: lo = heston_parameters(.0025_dp,.04_dp,.0025_dp,.04_dp,-.98_dp)
    type(heston_parameters), parameter :: hi = heston_parameters(.55_dp,14._dp,.55_dp,2._dp,.45_dp)
    type(heston_parameters), parameter :: seeds(2) = [heston_parameters(.04_dp,2._dp,.05_dp,.55_dp,-.7_dp), &
        heston_parameters(.07_dp,.65_dp,.08_dp,1.1_dp,-.85_dp)]
    type(bates_jumps), parameter :: jump_lo = bates_jumps(0._dp,-.60_dp,.02_dp)
    type(bates_jumps), parameter :: jump_hi = bates_jumps(3.5_dp,.30_dp,.65_dp)
    type(bates_jumps), parameter :: jump_seeds(3) = [bates_jumps(.75_dp,-.13_dp,.21_dp), &
        bates_jumps(.3_dp,-.30_dp,.35_dp),bates_jumps(1.4_dp,.01_dp,.12_dp)]
    type(bates_jumps), parameter :: no_jump = bates_jumps(0._dp,0._dp,0._dp)
    type target_strikes
        real(dp), allocatable :: strike(:)
    end type target_strikes
    type(heston_price_slice), allocatable :: train(:)
    type(target_strikes), allocatable :: test(:)
    type(heston_fit_result) :: fit, best
    type(bates_fit_result) :: jump_fit, best_jump
    type(heston_parameters) :: jump_seed
    type(essvi_fit_result) :: smile
    type(ssvi_price) :: point
    type(heston_result), allocatable :: option(:), reference(:), jump_option(:)
    real(dp), allocatable :: forward(:),df(:),pv(:),x(:),target(:)
    integer, allocatable :: n(:)
    real(dp) :: spot,maturity,k,c,p,essvi_call,essvi_put,heston_call,heston_put,nan,parity,audit
    integer :: ne,nq,i,j,knot,seed,best_seed,nf,hs,es
    integer(int64) :: evals
    character(32) :: flag
    integer :: max_heston_iterations,max_bates_iterations,bates_seed,bs
    logical :: include_bates,nested
    real(dp) :: bc,bp,jump_audit
    include_bates = .false.
    max_heston_iterations = 24
    max_bates_iterations = 32
    do i=1,command_argument_count()
        call get_command_argument(i,flag)
        select case(trim(flag))
        case ('--bates')
            include_bates = .true.
        case ('--more-iterations')
            max_heston_iterations = 80
            max_bates_iterations = 80
        case ('--synthetic')
            max_heston_iterations = 100
            max_bates_iterations = 100
        case default
            error stop 'Unknown comparison option'
        end select
    end do

    nan = ieee_value(0._dp,ieee_quiet_nan)
    read(*,*) ne,spot
    if (ne < 2 .or. ne > 16 .or. .not. ieee_is_finite(spot)) error stop 'bad holdout panel size'
    if (spot <= 0) error stop 'bad holdout spot'
    allocate(train(ne),test(ne),forward(ne),df(ne),pv(ne),n(ne),x(8192),target(8192))
    knot = 0
    do i = 1,ne
        read(*,*) n(i),nq,maturity,df(i),forward(i)
        if (n(i) < 2 .or. n(i) > 64 .or. nq < 0 .or. nq > 64) error stop 'bad slice size'
        if (.not. all(ieee_is_finite([maturity,df(i),forward(i)]))) error stop 'bad carry'
        if (min(maturity,df(i),forward(i)) <= 0) error stop 'bad carry'
        pv(i) = df(i)*forward(i)
        associate(s=>train(i))
            s%spot = spot
            s%maturity = maturity
            s%rate = -log(df(i))/maturity
            s%dividend_yield = s%rate-log(forward(i)/spot)/maturity
            allocate(s%side(n(i)),s%strike(n(i)),s%price(n(i)),test(i)%strike(nq))
            do j = 1,n(i)
                read(*,*) k,c,p
                if (.not. all(ieee_is_finite([k,c,p]))) error stop 'bad training price'
                if (k <= 0 .or. min(c,p) < 0) error stop 'bad training price'
                s%strike(j) = k
                s%side(j) = merge(qf_put,qf_call,k < forward(i))
                s%price(j) = merge(p,c,s%side(j) == qf_put)
                knot = knot+1
                x(knot) = log(k/forward(i))
                target(knot) = c/pv(i)
            end do
            do j = 1,nq
                read(*,*) test(i)%strike(j)
                if (.not. ieee_is_finite(test(i)%strike(j))) error stop 'bad query strike'
                if (test(i)%strike(j) <= 0) error stop 'bad query strike'
            end do
        end associate
    end do
    smile = fit_essvi_prices(n,x(:knot),target(:knot),pv)
    best_seed = 0
    best%status = qf_invalid
    best%rmse = nan
    best%rank = 0
    best%at_bound = .false.
    do seed = 1,size(seeds)
        fit = fit_heston_prices(train,seeds(seed),lo,hi,max_iterations=max_heston_iterations,fast_quadrature=.true.)
        if (.not. ieee_is_finite(fit%rmse)) cycle
        if (best_seed /= 0) then
            if (fit%rmse >= best%rmse) cycle
        end if
        best = fit
        best_seed = seed
    end do
    audit = nan
    if (best_seed /= 0) then
        audit = 0
        do i = 1,ne
            associate(s=>train(i))
                allocate(option(n(i)),reference(n(i)))
                call heston_price_strip(s%side,s%spot,s%strike,s%maturity,s%rate,s%dividend_yield,best%model, &
                    option,evals,nf,1.0e-11_dp,fast_quadrature=.true.)
                call heston_price_strip(s%side,s%spot,s%strike,s%maturity,s%rate,s%dividend_yield,best%model, &
                    reference,evals,nf,1.0e-11_dp)
                if (any(option%status /= qf_ok) .or. any(reference%status /= qf_ok)) error stop 'Heston training audit failed'
                audit = max(audit,maxval(abs(option%price-reference%price)))
                deallocate(option,reference)
            end associate
        end do
        if (audit > 1.0e-5_dp) error stop 'Fast Heston training prices disagree with adaptive reference'
    end if
    bates_seed = 0
    nested = .false.
    best_jump%fit%status = qf_invalid
    best_jump%fit%rank = 0
    best_jump%fit%at_bound = .false.
    best_jump%fit%rmse = nan
    best_jump%jumps = no_jump
    jump_audit = nan
    if (include_bates .and. best_seed /= 0) then
        ! The no-jump candidate is always available, but keep the unrestricted
        ! fit diagnostics separate so model selection does not hide weak identification.
        do seed = 1,size(jump_seeds)
            jump_seed = best%model
            if (seed == 3) jump_seed = seeds(1)
            jump_fit = fit_bates_prices(train,jump_seed,lo,hi,jump_seeds(seed),jump_lo,jump_hi, &
                                       max_iterations=max_bates_iterations,fast_quadrature=.true.)
            if (.not. ieee_is_finite(jump_fit%fit%rmse)) cycle
            if (bates_seed /= 0) then
                if (jump_fit%fit%rmse >= best_jump%fit%rmse) cycle
            end if
            best_jump = jump_fit
            bates_seed = seed
        end do
        nested = .true.
        if (bates_seed /= 0) nested = best_jump%fit%rmse >= best%rmse-2.0e-10_dp
        if (.not. nested) then
            jump_audit = 0
            do i = 1,ne
                associate(s=>train(i))
                    allocate(option(n(i)),reference(n(i)))
                    call bates_price_strip(s%side,s%spot,s%strike,s%maturity,s%rate,s%dividend_yield,best_jump%fit%model, &
                        best_jump%jumps,option,evals,nf,1.0e-11_dp,fast_quadrature=.true.)
                    call bates_price_strip(s%side,s%spot,s%strike,s%maturity,s%rate,s%dividend_yield,best_jump%fit%model, &
                        best_jump%jumps,reference,evals,nf,1.0e-11_dp)
                    if (any(option%status /= qf_ok) .or. any(reference%status /= qf_ok)) error stop 'Bates training audit failed'
                    jump_audit = max(jump_audit,maxval(abs(option%price-reference%price)))
                    deallocate(option,reference)
                end associate
            end do
            if (jump_audit > 1.0e-5_dp) error stop 'Fast Bates training prices disagree with adaptive reference'
        end if
    end if
    ! Score any available fitted iterate; emit fit status separately so coverage is honest.
    if (smile%status /= qf_ok) smile%rms = nan
    print '(3(i0,a),es24.16e3,a,es24.16e3,a,i0,a,i0,a,es24.16e3)', best%status,',',best%rank,',', &
          merge(1,0,best%at_bound),',',best%rmse*spot,',',smile%rms,',',best_seed,',',merge(1,0,smile%converged),',',audit
    if (include_bates) then
        print '(5(i0,a),4(es24.16e3,a),es24.16e3)', best_jump%fit%status,',',best_jump%fit%rank,',', &
            merge(1,0,best_jump%fit%at_bound),',',bates_seed,',',merge(1,0,nested),',',best_jump%fit%rmse*spot,',', &
            best_jump%jumps%intensity,',',best_jump%jumps%log_mean,',',best_jump%jumps%log_stddev,',',jump_audit
        print '(a)', 'slice,query,heston_status,essvi_status,heston_call,heston_put,essvi_call,essvi_put,'// &
                     'bates_status,bates_call,bates_put'
    else
        print '(a)', 'slice,query,heston_status,essvi_status,heston_call,heston_put,essvi_call,essvi_put'
    end if
    do i = 1,ne
        nq = size(test(i)%strike)
        allocate(option(nq))
        option = heston_result(nan,nan,qf_invalid,0)
        if (best_seed /= 0) then
            associate(s=>train(i))
                call heston_price_strip(merge(qf_put,qf_call,test(i)%strike < forward(i)),s%spot,test(i)%strike, &
                    s%maturity,s%rate,s%dividend_yield,best%model,option,evals,nf)
            end associate
        end if
        if (include_bates) then
            allocate(jump_option(nq))
            jump_option = heston_result(nan,nan,qf_invalid,0)
            if (nested) then
                jump_option = option
            else if (bates_seed /= 0) then
                associate(s=>train(i))
                    call bates_price_strip(merge(qf_put,qf_call,test(i)%strike < forward(i)),s%spot,test(i)%strike, &
                        s%maturity,s%rate,s%dividend_yield,best_jump%fit%model,best_jump%jumps,jump_option,evals,nf)
                end associate
            end if
        end if
        do j = 1,nq
            k = test(i)%strike(j)
            parity = pv(i)-df(i)*k
            hs = option(j)%status
            es = smile%status
            heston_call = nan
            heston_put = nan
            essvi_call = nan
            essvi_put = nan
            if (hs == qf_ok) then
                if (k < forward(i)) then
                    heston_put = option(j)%price
                    heston_call = heston_put+parity
                else
                    heston_call = option(j)%price
                    heston_put = heston_call-parity
                end if
            end if
            if (es == qf_ok) then
                point = evaluate_essvi(smile,i,log(k/forward(i)))
                es = point%status
                if (es == qf_ok) then
                    essvi_call = black_price(qf_call,forward(i),k,df(i),sqrt(point%variance))
                    essvi_put = black_price(qf_put,forward(i),k,df(i),sqrt(point%variance))
                    if (.not. all(ieee_is_finite([essvi_call,essvi_put]))) es = qf_invalid
                end if
            end if
            if (include_bates) then
                bc = nan
                bp = nan
                bs = jump_option(j)%status
                if (bs == qf_ok) then
                    if (k < forward(i)) then
                        bp = jump_option(j)%price
                        bc = bp+parity
                    else
                        bc = jump_option(j)%price
                        bp = bc-parity
                    end if
                end if
                print '(i0,3(a,i0),4(a,es24.16e3),a,i0,2(a,es24.16e3))',i,',',j,',',hs,',',es,',', &
                      heston_call,',',heston_put,',',essvi_call,',',essvi_put,',',bs,',',bc,',',bp
            else
            print '(i0,3(a,i0),4(a,es24.16e3))',i,',',j,',',hs,',',es,',', &
                  heston_call,',',heston_put,',',essvi_call,',',essvi_put
            end if
        end do
        deallocate(option)
        if (allocated(jump_option)) deallocate(jump_option)
    end do
end program heston_essvi_holdout
