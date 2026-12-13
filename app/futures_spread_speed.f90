program futures_spread_speed
    use iso_fortran_env, only: int64
    use qf_dates, only: iso_day
    use qf_equity, only: dp, qf_call, qf_put, qf_ok
    use qf_futures_spread, only: futures_spread_market, kirk_spread_result, bjerksund_spread_result, &
        kirk_futures_spread_strip, bjerksund_stensland_futures_spread_strip, futures_premium_style
    implicit none
    integer, parameter :: n = 242, reps = 7500
    type(futures_spread_market) :: market
    type(kirk_spread_result) :: kirk(n)
    type(bjerksund_spread_result) :: bs(n)
    integer :: j, k, pass, side(n)
    real(dp) :: strike(n), rho, total(2), seconds(2)
    integer(int64) :: start, finish, ticks

    market = futures_spread_market(iso_day('2026-01-01'), iso_day('2027-01-01'), iso_day('2027-02-01'), &
        iso_day('2027-04-01'), futures_premium_style, 78.0_dp, 75.0_dp, 0.97_dp)
    do j = 1,n
        side(j) = merge(qf_call,qf_put,mod(j,2)==1)
        strike(j) = -30.0_dp+0.5_dp*((j-1)/2)
    end do
    total = 0.0_dp
    do pass = 1,2
        call system_clock(start,ticks)
        do k = 1,reps
            rho = 0.60_dp+0.39_dp*real(mod(k,61),dp)/60
            if (pass == 1) then
                call kirk_futures_spread_strip(market,0.36_dp,0.32_dp,rho,side,strike,kirk)
                if (any(kirk%status /= qf_ok)) error stop 'Kirk benchmark inputs'
                total(pass) = total(pass)+sum(kirk%price)
            else
                call bjerksund_stensland_futures_spread_strip(market,0.36_dp,0.32_dp,rho,side,strike,bs)
                if (any(bs%status /= qf_ok)) error stop 'Bjerksund benchmark inputs'
                total(pass) = total(pass)+sum(bs%price)
            end if
        end do
        call system_clock(finish)
        seconds(pass) = real(finish-start,dp)/ticks
    end do
    print '(a)', 'engine,contracts,seconds,checksum'
    print '(a,i0,",",f10.6,",",es24.16e3)', 'kirk,', n*reps, seconds(1), total(1)
    print '(a,i0,",",f10.6,",",es24.16e3)', 'bjerksund,', n*reps, seconds(2), total(2)
end program futures_spread_speed
