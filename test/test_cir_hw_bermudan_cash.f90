program test_cir_hw_bermudan_cash
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_cir_equity, only: cir_parameters
    use qf_cir_hw_compare, only: cir_hw_match,match_cir_hw
    use qf_cir_hw_bermudan_compare, only: cir_hw_bermudan_result,compare_cir_hw_bermudan_strip
    use qf_cash, only: cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(cir_parameters) :: cir
    type(cir_hw_match) :: match
    type(cir_hw_bermudan_result) :: pre(2),post(2),base(2)
    type(cash_dividends) :: cash
    type(exercise_schedule) :: exercise
    integer :: status
    integer, parameter :: side(2)=[qf_call,qf_put]
    real(dp), parameter :: k(2)=100._dp,s=100._dp,q=0._dp,vol=.22_dp
    integer(int64), parameter :: seed=82528190_int64

    cir=cir_parameters(.025_dp,.25_dp,.04_dp,.20_dp,0._dp)
    match=match_cir_hw(7._dp,cir)
    call make_cash_dividends([3.5_dp],[12._dp],cash,status)
    if (status/=qf_ok) error stop 'cash fixture'
    call make_exercise_schedule([3.5_dp],exercise,status)
    if (status/=qf_ok) error stop 'exercise fixture'
    pre=compare_cir_hw_bermudan_strip(side,s,k,q,vol,match,exercise,0,0,seed,128,42,128,dividends=cash)
    post=compare_cir_hw_bermudan_strip(side,s,k,q,vol,match,exercise,0,0,seed,128,42,128, &
                                      dividends=cash,before_cash=.false.)
    if (any(pre%cir_bermudan%status/=qf_ok).or.any(post%cir_bermudan%status/=qf_ok)) error stop 'CIR status'
    if (any(pre%hw%status/=qf_ok).or.any(post%hw%status/=qf_ok)) error stop 'Hull-White status'
    if (any(abs(pre%hw%european-[25.86867_dp,17.71373_dp])>.0003_dp)) error stop 'cash Europeans'
    if (any(abs(pre%hw_premium-[.38152_dp,.27198_dp])>.001_dp)) error stop 'before-cash Hull-White premiums'
    if (any(abs(post%hw_premium-[.01171_dp,2.59059_dp])>.001_dp)) error stop 'after-cash Hull-White premiums'
    if (pre(1)%cir_premium<=post(1)%cir_premium) error stop 'CIR call ordering'
    if (pre(2)%cir_premium>=post(2)%cir_premium) error stop 'CIR put ordering'
    if (.not.all(ieee_is_nan(pre%hw_mc_premium)).or..not.all(ieee_is_nan(pre%hw%standard_error))) &
        error stop 'cash must not use the no-cash Monte Carlo estimator'
    call make_exercise_schedule([real(dp)::],exercise,status)
    base=compare_cir_hw_bermudan_strip(side,s,k,q,vol,match,exercise,0,0,seed,128,42,128,dividends=cash)
    if (any(base%hw_premium/=0).or.any(base%cir_premium/=0)) error stop 'European exercise premium'
    call make_cash_dividends([7._dp],[12._dp],cash,status)
    base=compare_cir_hw_bermudan_strip(side,s,k,q,vol,match,exercise,0,0,seed,128,42,128,dividends=cash)
    if (any(base%hw%status/=qf_invalid).or.any(base%cir_bermudan%status/=qf_invalid)) error stop 'expiry cash scope'
    print '(a)', 'Same-curve cash dividends: verified timing, common European baseline, and unsupported expiry cash.'
end program
