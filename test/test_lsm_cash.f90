program test_lsm_cash
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_longstaff_schwartz, only: lsm_result,lsm_bermudan_price
    use qf_fd, only: fd_result,finite_difference_price
    implicit none
    type(exercise_schedule) :: schedule,shifted
    type(cash_dividends) :: dividends,bad
    type(lsm_result) :: a,b
    type(fd_result) :: ref
    integer :: status,side,i
    real(dp) :: rate,yield,t,vol,gap,diff
    logical :: before

    ! Calls and puts prefer opposite sides of the same cash drop.
    call make_exercise_schedule([.25_dp],schedule,status)
    call make_cash_dividends([.25_dp],[20._dp],dividends,status)
    a=lsm_bermudan_price(qf_call,115._dp,100._dp,.5_dp,0._dp,0._dp,0._dp,schedule, &
        dividends=dividends,exercise_before_cash=.true.)
    b=lsm_bermudan_price(qf_call,115._dp,100._dp,.5_dp,0._dp,0._dp,0._dp,schedule,dividends=dividends)
    if (any([a%status,b%status]/=qf_ok)) error stop 'deterministic cash case failed'
    if (a%price/=15 .or. b%price/=0 .or. a%early_exercise_fraction/=1 .or. b%early_exercise_fraction/=0) &
        error stop 'deterministic pre/post call ordering'

    call make_exercise_schedule([.25_dp-2*epsilon(.25_dp)],shifted,status)
    b=lsm_bermudan_price(qf_call,115._dp,100._dp,.5_dp,0._dp,0._dp,0._dp,shifted, &
        dividends=dividends,exercise_before_cash=.true.)
    if (b%status/=qf_ok .or. a%price/=b%price) error stop 'roundoff-close date was not merged'

    ! After absorption, exercise at earliest available date for positive r
    ! and defer to maturity for negative r, regardless of fit rank.
    call make_cash_dividends([.25_dp],[1.e6_dp],dividends,status)
    do i=-1,1,2
        rate=i*.05_dp
        a=lsm_bermudan_price(qf_put,100._dp,100._dp,.5_dp,rate,0._dp,.2_dp,schedule,256,1024, &
            dividends=dividends)
        t=merge(.25_dp,.5_dp,rate>0)
        if (a%status/=qf_ok .or. abs(a%price-100*exp(-rate*t))>5.e-13_dp .or. a%standard_error/=0) &
            error stop 'absorbing stock value'
        if (a%early_exercise_fraction/=merge(1._dp,0._dp,rate>0)) error stop 'absorbing stock exercise'
    end do
    b=lsm_bermudan_price(qf_put,100._dp,100._dp,.5_dp,.05_dp,0._dp,.2_dp,pricing_paths=256,dividends=dividends)
    if (b%status/=qf_ok .or. b%training_paths/=0 .or. abs(b%price-100*exp(-.025_dp))>5.e-13_dp) &
        error stop 'expiry-only cash event'
    b=lsm_bermudan_price(qf_put,100._dp,100._dp,.5_dp,.05_dp,0._dp,.2_dp,dividends=bad)
    if (b%status/=qf_invalid) error stop 'uninitialized cash schedule accepted'
    call make_cash_dividends([.5_dp],[1._dp],dividends,status)
    b=lsm_bermudan_price(qf_put,100._dp,100._dp,.5_dp,.05_dp,0._dp,.2_dp,dividends=dividends)
    if (b%status/=qf_invalid) error stop 'cash permitted at expiry'
    call make_cash_dividends([.12_dp,.25_dp],[0._dp,0._dp],dividends,status)
    a=lsm_bermudan_price(qf_put,93._dp,100._dp,.5_dp,.05_dp,0._dp,.2_dp,schedule,4096,16384,2)
    b=lsm_bermudan_price(qf_put,93._dp,100._dp,.5_dp,.05_dp,0._dp,.2_dp,schedule,4096,16384,2, &
        dividends,exercise_before_cash=.true.)
    if (any([a%status,b%status]/=qf_ok)) error stop 'zero cash rejected'
    if (a%price/=b%price .or. a%standard_error/=b%standard_error .or. &
        a%early_exercise_fraction/=b%early_exercise_fraction) error stop 'zero-valued dividends changed sampling'

    ! Several decisions and two cash events. The 1D solver is post-cash
    ! by default; for the pre-cash witness shift the coincident decision
    ! a tiny interval earlier (the corresponding left-hand price limit).
    call make_exercise_schedule([.15_dp,.5_dp,.75_dp],schedule,status)
    call make_exercise_schedule([.15_dp-1.e-8_dp,.5_dp,.75_dp],shifted,status)
    call make_cash_dividends([.15_dp,.65_dp],[4._dp,3._dp],dividends,status)
    vol=.25_dp
    gap=0
    do side=qf_put,qf_call,2
        rate=.05_dp
        yield=.01_dp
        do i=0,1
            before=i==1
            a=lsm_bermudan_price(side,100._dp,100._dp,1._dp,rate,yield,vol,schedule,65536,262144,451, &
                dividends,before)
            if (before) then
                ref=finite_difference_price(side,100._dp,100._dp,1._dp,rate,yield,vol,768,1536, &
                    concentrated=.true.,exercise=shifted,dividends=dividends)
            else
                ref=finite_difference_price(side,100._dp,100._dp,1._dp,rate,yield,vol,768,1536, &
                    concentrated=.true.,exercise=schedule,dividends=dividends)
            end if
            if (any([a%status,ref%status]/=qf_ok)) error stop 'multi-date cash LSM or FD failed'
            diff=a%price-ref%price
            print '(a,i2,a,l1,3(a,f11.7))','side=',side,' before=',before,' MC=',a%price,' FD=',ref%price, &
                ' SE=',a%standard_error
            if (a%standard_error<=0 .or. diff>4*a%standard_error .or. -diff>4*a%standard_error+.07_dp) &
                error stop 'multi-date cash agreement'
            gap=max(gap,abs(diff))
        end do
    end do
    print '(a,f11.7)', 'LSM cash multi-date max grid gap: ',gap
end program test_lsm_cash
