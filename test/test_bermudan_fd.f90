program test_bermudan_fd
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_exercise, only: exercise_event_grid
    use qf_fd, only: exercise_schedule,make_exercise_schedule,make_business_day_exercise, &
        cash_dividends,make_cash_dividends,finite_difference_price,fd_result
    use qf_discount, only: forward_path
    implicit none
    type(exercise_schedule) :: schedule,empty,invalid
    type(cash_dividends) :: dividends
    type(fd_result) :: a,b,c,d
    type(forward_path) :: rates
    integer :: status,valuation,expiry,july3,u,ios,side,i
    real(dp) :: t,s,k,r,q,vol,e,cash,ref,worst,expected
    real(dp), allocatable :: tau(:)

    valuation=iso_day('2026-07-02')
    expiry=iso_day('2026-07-08')
    july3=iso_day('2026-07-03')
    t=actual_365_fixed(valuation,expiry)
    call make_business_day_exercise(valuation,expiry,[july3],schedule,status,include_valuation=.true.)
    if (status/=qf_ok) error stop 'invalid business calendar'
    call exercise_event_grid(schedule,t,tau,status)
    if (status/=qf_ok .or. size(tau)/=3) error stop 'wrong business decisions'
    if (maxval(abs(tau-[6,2,1]/365._dp))>1.e-15_dp) error stop 'weekend or holiday included'

    call make_exercise_schedule([real(dp)::],empty,status)
    if (status/=qf_ok) error stop 'empty schedule not supported'
    call make_exercise_schedule([.1_dp,.1_dp],invalid,status)
    if (status/=qf_invalid) error stop 'duplicate times accepted'
    a=finite_difference_price(qf_put,90._dp,100._dp,.25_dp,.05_dp,0._dp,.2_dp,128,128,exercise=invalid)
    if (a%status/=qf_invalid) error stop 'invalid schedule used'
    call make_exercise_schedule([.25_dp],schedule,status)
    a=finite_difference_price(qf_put,90._dp,100._dp,.25_dp,.05_dp,0._dp,.2_dp,128,128,exercise=schedule)
    if (a%status/=qf_invalid) error stop 'maturity exercise duplicated'
    a=finite_difference_price(qf_put,90._dp,100._dp,0._dp,.05_dp,0._dp,.2_dp,128,128,exercise=empty)
    if (a%status/=qf_ok .or. a%price/=10) error stop 'empty schedule at expiry'

    ! A put with an absorbing zero stock can only benefit from earlier
    ! receipt of the strike; a deterministic curve gives an exact answer.
    call make_exercise_schedule([.1_dp],schedule,status)
    rates%ends=[.06_dp,.25_dp]; rates%rates=[.09_dp,.04_dp]
    a=finite_difference_price(qf_put,1.e-6_dp,100._dp,.25_dp,.05_dp,0._dp,0._dp,128,128, &
        rate_path=rates,exercise=schedule)
    expected=100*exp(-.09_dp*.06_dp-.04_dp*.04_dp)-1.e-6_dp
    if (a%status/=qf_ok .or. abs(a%price-expected)>1.e-12_dp) error stop 'deterministic scheduled curve value'

    ! A deterministic call just before, vs exactly at, a cash jump:
    ! coincident exercise uses the post-dividend spot.
    call make_cash_dividends([.1_dp],[20._dp],dividends,status)
    a=finite_difference_price(qf_call,115._dp,100._dp,.25_dp,0._dp,0._dp,0._dp,128,128, &
        dividends=dividends,exercise=schedule)
    call make_exercise_schedule([.1_dp-1.e-5_dp],schedule,status)
    b=finite_difference_price(qf_call,115._dp,100._dp,.25_dp,0._dp,0._dp,0._dp,128,128, &
        dividends=dividends,exercise=schedule)
    if (a%status/=qf_ok .or. abs(a%price)>1.e-12_dp) error stop 'coincident cash/exercise must use post-jump spot'
    if (b%status/=qf_ok .or. abs(b%price-15)>1.e-12_dp) error stop 'unavailable pre-dividend exercise'

    open(newunit=u,file='fixtures/bermudan_one_date_scipy.csv',status='old',action='read')
    read(u,*)
    worst=0
    do i=1,16
        read(u,*,iostat=ios) side,s,k,t,r,q,vol,e,cash,ref
        if (ios/=0) error stop 'bad Bermudan reference data'
        call make_exercise_schedule([e],schedule,status)
        call make_cash_dividends([e],[cash],dividends,status)
        a=finite_difference_price(side,s,k,t,r,q,vol,1024,1536,dividends=dividends,concentrated=.true.,exercise=schedule)
        b=finite_difference_price(side,s,k,t,r,q,vol,1024,1536,dividends=dividends,concentrated=.true., &
            exercise=schedule,american=.true.)
        c=finite_difference_price(side,s,k,t,r,q,vol,1024,1536,dividends=dividends,concentrated=.true., &
            exercise=schedule,american=.false.)
        if (any([a%status,b%status,c%status]/=qf_ok)) error stop 'Bermudan price unavailable'
        if (a%price<c%price-1.e-10_dp .or. a%price>b%price+1.e-10_dp) error stop 'exercise ordering violation'
        d=finite_difference_price(side,s,k,t,r,q,vol,1024,6144,dividends=dividends,concentrated=.true.,exercise=schedule)
        if (d%status/=qf_ok) error stop 'refined Bermudan price unavailable'
        worst=max(worst,abs(d%price-ref))
    end do
    read(u,*,iostat=ios)
    if (ios/=iostat_end .or. worst>4.e-4_dp) then
        print *,worst
        error stop 'independent Gaussian quadrature comparison failed'
    end if
    close(u)
    a=finite_difference_price(qf_put,91._dp,100._dp,.4_dp,.05_dp,.02_dp,.25_dp,128,128,exercise=empty)
    d=finite_difference_price(qf_put,91._dp,100._dp,.4_dp,.05_dp,.02_dp,.25_dp,128,128,exercise=empty,american=.false.)
    if (a%status/=qf_ok .or. d%status/=qf_ok .or. a%price/=d%price) error stop 'empty schedule not European'
    print '(a,es13.5)', 'Bermudan: 16 independent one-date integrals; max error ',worst
end program test_bermudan_fd
