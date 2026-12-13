program test_longstaff_schwartz
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,bsm_result,bsm_price_greeks
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_longstaff_schwartz, only: lsm_result,lsm_bermudan_price
    use qf_fd, only: fd_result,finite_difference_price
    implicit none
    type(exercise_schedule) :: schedule,bad
    type(lsm_result) :: mc,rep,alt
    type(bsm_result) :: black
    type(fd_result) :: fd
    integer :: u,i,side,status
    real(dp) :: s,k,t,r,q,vol,e,cash,ref,worst_eur,worst_once,gap,nan

    worst_eur=0
    do side=qf_put,qf_call,2
        mc=lsm_bermudan_price(side,101._dp,100._dp,.83_dp,.04_dp,.015_dp,.28_dp,seed=17)
        black=bsm_price_greeks(side,101._dp,100._dp,.83_dp,.04_dp,.015_dp,.28_dp)
        call check(mc,black%price,0._dp)
        if (mc%training_paths/=0 .or. mc%early_exercise_fraction/=0) error stop 'unexpected European exercise'
        if (abs((mc%ci_upper-mc%price)/mc%standard_error-1.96_dp)>1.e-10_dp) error stop 'wrong CI'
        worst_eur=max(worst_eur,abs(mc%price-black%price))
    end do

    ! Changing the training count cannot change held-out draws. Time zero is
    ! the only early date here and an OTM put cannot exercise there.
    call make_exercise_schedule([0._dp],schedule,status)
    mc=lsm_bermudan_price(qf_put,105._dp,100._dp,1._dp,.04_dp,0._dp,.20_dp,schedule,4096,32768,7)
    rep=lsm_bermudan_price(qf_put,105._dp,100._dp,1._dp,.04_dp,0._dp,.20_dp,schedule,4096,32768,7)
    alt=lsm_bermudan_price(qf_put,105._dp,100._dp,1._dp,.04_dp,0._dp,.20_dp,schedule,8192,32768,7)
    if (any([mc%status,rep%status,alt%status]/=qf_ok)) error stop 'today-only schedule failed'
    if (mc%training_paths/=4096 .or. alt%training_paths/=8192) error stop 'today training not run'
    if (any([rep%price,alt%price]/=mc%price) .or. any([rep%standard_error,alt%standard_error]/=mc%standard_error)) &
        error stop 'training changes held-out draws'
    mc=lsm_bermudan_price(qf_put,45._dp,100._dp,.5_dp,.08_dp,0._dp,.1_dp,schedule,4096,32768,7)
    if (mc%status/=qf_ok .or. mc%price/=55._dp .or. mc%standard_error/=0 .or. mc%pricing_paths/=0) &
        error stop 'training decision should exercise immediately'

    ! With no diffusion, maximize discounted payoff at the listed times.
    call make_exercise_schedule([.25_dp,.5_dp],schedule,status)
    mc=lsm_bermudan_price(qf_put,60._dp,100._dp,1._dp,.10_dp,0._dp,0._dp,schedule)
    if (mc%status/=qf_ok .or. abs(mc%price-(100*exp(-.025_dp)-60))>1.e-12_dp) error stop 'deterministic put'
    if (mc%standard_error/=0 .or. mc%early_exercise_fraction/=1._dp) error stop 'deterministic statistics'
    mc=lsm_bermudan_price(qf_call,100._dp,99._dp,0._dp,.10_dp,0._dp,.25_dp)
    if (mc%status/=qf_ok .or. mc%price/=1._dp) error stop 'at expiry'
    mc=lsm_bermudan_price(qf_call,100._dp,99._dp,0._dp,.10_dp,0._dp,.25_dp,schedule)
    if (mc%status/=qf_invalid) error stop 'schedule beyond expiry accepted'
    mc=lsm_bermudan_price(qf_call,100._dp,99._dp,1._dp,.10_dp,0._dp,.25_dp,bad)
    if (mc%status/=qf_invalid) error stop 'uninitialized schedule accepted'
    mc=lsm_bermudan_price(qf_call,100._dp,99._dp,1._dp,.10_dp,0._dp,.25_dp,pricing_paths=1)
    if (mc%status/=qf_invalid) error stop 'bad path count accepted'
    nan=ieee_value(0._dp,ieee_quiet_nan)
    mc=lsm_bermudan_price(qf_call,100._dp,99._dp,1._dp,.10_dp,0._dp,nan)
    if (mc%status/=qf_invalid .or. .not. ieee_is_nan(mc%price)) error stop 'NaN not rejected'

    ! No in-the-money calibration paths; QuantLib's zero-fit fallback.
    mc=lsm_bermudan_price(qf_call,10._dp,100._dp,1._dp,0._dp,0._dp,.05_dp,schedule,128,512)
    if (mc%status/=qf_ok .or. mc%price/=0 .or. mc%sparse_dates/=2 .or. mc%positive_payoff_paths/=0) &
        error stop 'sparse-date fallback'
    ! Near-constant in-the-money states force a reduced-rank fit.
    mc=lsm_bermudan_price(qf_put,10._dp,100._dp,1._dp,0._dp,0._dp,1.e-18_dp,schedule,128,512)
    if (mc%status/=qf_ok .or. abs(mc%price-90._dp)>1.e-12_dp .or. mc%reduced_rank_dates/=2) &
        error stop 'reduced-rank fit'

    ! Independent one-date quadrature cases, ignoring cash-dividend rows.
    open(newunit=u,file='fixtures/bermudan_one_date_scipy.csv',status='old',action='read')
    read(u,*)
    worst_once=0
    do i=1,16
        read(u,*) side,s,k,t,r,q,vol,e,cash,ref
        if (cash/=0) cycle
        call make_exercise_schedule([e],schedule,status)
        mc=lsm_bermudan_price(side,s,k,t,r,q,vol,schedule,65536,262144,710+i)
        call check(mc,ref,.05_dp)
        worst_once=max(worst_once,abs(mc%price-ref))
    end do
    close(u)

    ! Multi-date rollback compared with the unrelated finite-difference scheme.
    call make_exercise_schedule([.25_dp,.5_dp,.75_dp],schedule,status)
    gap=0
    do side=qf_put,qf_call,2
        if (side==qf_put) then
            r=.05_dp
            q=0
        else
            r=.03_dp
            q=.09_dp
        end if
        mc=lsm_bermudan_price(side,100._dp,100._dp,1._dp,r,q,.20_dp,schedule,65536,262144,204)
        fd=finite_difference_price(side,100._dp,100._dp,1._dp,r,q,.20_dp,768,1536,exercise=schedule,concentrated=.true.)
        if (fd%status/=qf_ok) error stop 'FD comparison unavailable'
        if (mc%early_exercise_fraction<.01_dp .or. mc%early_exercise_fraction>.9_dp) error stop 'not exercising'
        call check(mc,fd%price,.06_dp)
        gap=max(gap,abs(mc%price-fd%price))
        print '(a,i2,3(a,f11.7))','side=',side,' MC=',mc%price,' FD=',fd%price,' SE=',mc%standard_error
    end do
    print '(a,3f10.6)', 'LSM max gaps (Black, one-date integration, multi-date FD): ',worst_eur,worst_once,gap
contains
    subroutine check(out,ref,bias_allowance)
        type(lsm_result), intent(in) :: out
        real(dp), intent(in) :: ref,bias_allowance
        if (out%status/=qf_ok) error stop 'MC result unavailable'
        if (out%standard_error<=0 .or. out%pricing_paths<2) error stop 'invalid MC uncertainty'
        if (out%price-ref>4*out%standard_error .or. ref-out%price>4*out%standard_error+bias_allowance) then
            print *,out%price,ref,out%standard_error,bias_allowance
            error stop 'LSM comparison outside tolerance'
        end if
    end subroutine check
end program test_longstaff_schwartz
