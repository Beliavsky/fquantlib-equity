program test_local_vol
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put,bsm_result,bsm_price_greeks
    use qf_fd, only: fd_result,fd_invalid_local_vol,local_vol_fd_price,finite_difference_price, &
        cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_discount, only: forward_path
    implicit none
    real(dp), parameter :: s=100._dp,t=270._dp/365,r=.04_dp,q=.055_dp,flat_vol=.24_dp
    type(fd_result) :: same,value,coarse
    type(bsm_result) :: exact
    type(cash_dividends) :: div
    type(exercise_schedule) :: dates
    type(forward_path) :: rate_path
    character(100) :: header
    real(dp) :: k,reference,fine_err,coarse_err,w
    integer :: nx_is_cluster,side,am,unit,io,count,status

    do nx_is_cluster=0,1
        do am=0,1
            do side=-1,1,2
                same=finite_difference_price(side,s,105._dp,t,r,q,flat_vol,120,160,american=am==1, &
                    concentrated=nx_is_cluster==1)
                value=local_vol_fd_price(side,s,105._dp,t,r,q,constant,flat_vol,120,160,american=am==1, &
                    concentrated=nx_is_cluster==1)
                call equal_results(same,value)
            end do
        end do
    end do

    call make_cash_dividends([.30_dp],[4._dp],div,status)
    if (status/=qf_ok) error stop 'cash setup'
    call make_exercise_schedule([.17_dp,.41_dp],dates,status)
    if (status/=qf_ok) error stop 'exercise setup'
    rate_path = forward_path([.30_dp,t],[.02_dp,.06_dp])
    same=finite_difference_price(qf_put,s,100._dp,t,r,q,flat_vol,150,180,dividends=div, &
        rate_path=rate_path,exercise=dates,concentrated=.true.)
    value=local_vol_fd_price(qf_put,s,100._dp,t,r,q,constant,flat_vol,150,180,dividends=div, &
        rate_path=rate_path,exercise=dates,concentrated=.true.)
    call equal_results(same,value)

    ! Position-independent diffusion has a known integrated variance.
    w=sqrt(.04_dp+.04_dp*t)
    exact=bsm_price_greeks(qf_call,s,103._dp,t,r,q,w)
    value=local_vol_fd_price(qf_call,s,103._dp,t,r,q,time_only,.32_dp,800,1400,american=.false.,concentrated=.true.)
    if (value%status/=qf_ok .or. abs(value%price-exact%price)>.0015_dp) error stop 'time-only integrated variance'

    value=local_vol_fd_price(qf_put,s,105._dp,t,r,q,invalid_call,flat_vol,100,100)
    if (value%status/=fd_invalid_local_vol) error stop 'invalid callback must fail'
    value=local_vol_fd_price(qf_put,s,105._dp,t,r,q,not_finite,flat_vol,100,100)
    if (value%status/=fd_invalid_local_vol) error stop 'NaN callback must fail'
    value=local_vol_fd_price(qf_put,s,105._dp,0._dp,r,q,not_finite,flat_vol,100,100)
    if (value%status/=qf_ok .or. value%price/=5) error stop 'expiry must not sample callback'
    value=local_vol_fd_price(qf_put,s,105._dp,t,r,q,constant,0._dp,100,100)
    if (value%status/=qf_invalid) error stop 'zero mesh vol must fail'

    open(newunit=unit,file='fixtures/local_vol_quantlib_141.csv',action='read',status='old')
    read(unit,'(a)') header
    fine_err=0
    coarse_err=0
    count=0
    do
        read(unit,*,iostat=io) side,am,k,reference
        if (io==iostat_end) exit
        if (io/=0) error stop 'bad reference row'
        count=count+1
        value=local_vol_fd_price(side,s,k,t,r,q,smile,.32_dp,600,900,american=am==1,concentrated=.true.)
        coarse=local_vol_fd_price(side,s,k,t,r,q,smile,.32_dp,200,300,american=am==1,concentrated=.true.)
        if (value%status/=qf_ok .or. coarse%status/=qf_ok) error stop 'smile pricing failed'
        fine_err=max(fine_err,abs(value%price-reference))
        coarse_err=max(coarse_err,abs(coarse%price-reference))
        if (am==1 .and. value%price<max(0._dp,side*(s-k))-1.e-9_dp) error stop 'American payoff bound'
    end do
    close(unit)
    if (count/=12 .or. fine_err>.003_dp .or. fine_err>=coarse_err) error stop 'QuantLib price/refinement'
    write(*,'(a,2es13.4)') '12 QuantLib local-vol prices, maximum errors coarse and refined: ',coarse_err,fine_err
contains
    subroutine equal_results(a,b)
        type(fd_result), intent(in) :: a,b
        if (a%status/=qf_ok .or. b%status/=qf_ok) error stop 'constant local vol status'
        if (maxval(abs([a%price-b%price,a%delta-b%delta,a%gamma-b%gamma]))>2.e-10_dp) error stop 'constant-vol recovery'
    end subroutine equal_results

    pure real(dp) function constant(time,spot) result(vol)
        real(dp), intent(in) :: time,spot
        vol=flat_vol
    end function constant

    pure real(dp) function time_only(time,spot) result(vol)
        real(dp), intent(in) :: time,spot
        vol=sqrt(.04_dp+.08_dp*time)
    end function time_only

    pure real(dp) function smile(time,spot) result(vol)
        real(dp), intent(in) :: time,spot
        vol=.23_dp+.035_dp*time-.065_dp*tanh(1.7_dp*log(spot/100))
    end function smile

    pure real(dp) function invalid_call(time,spot) result(vol)
        real(dp), intent(in) :: time,spot
        ! Away from spot, so sampling only the base spot would miss it.
        vol=merge(-1._dp,flat_vol,spot>110)
    end function invalid_call

    pure real(dp) function not_finite(time,spot) result(vol)
        real(dp), intent(in) :: time,spot
        vol=ieee_value(0._dp,ieee_quiet_nan)
    end function not_finite
end program test_local_vol
