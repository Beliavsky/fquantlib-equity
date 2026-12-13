program fd_mesh_benchmark
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,bsm_price_greeks,bsm_result
    use qf_fd, only: finite_difference_price,fd_result,make_cash_dividends,cash_dividends
    use qf_fd_iv, only: fd_implied_vol,fd_iv_result
    implicit none
    integer, parameter :: space_steps = 160, time_steps = 240
    integer :: group,counts(2),iv_counts(2),wins(2,4),u,ios,side,early,n,j,m,i
    real(dp) :: totals(2,2,4),worst(2,2,4),spot,strike,t,r,q,vol,times(2),amounts(2),ref(4),strike_factor
    real(dp) :: elapsed(2),start,finish
    character(256) :: header
    type(bsm_result) :: exact
    type(cash_dividends) :: schedule

    totals = 0
    worst = 0
    counts = 0
    iv_counts = 0
    wins = 0
    elapsed = 0
    group = 1
    do j = 1,3
        do m = -1,1
            do i = qf_put,qf_call,2
                ! Maturities of 3, 6, and 9 days, and strikes 98/100/102.
                spot = 100
                strike_factor = 1+.02_dp*m
                strike = spot*strike_factor
                t = 3._dp*j/365
                r = .035_dp
                q = .01_dp
                vol = .24_dp
                exact = bsm_price_greeks(i,spot,strike,t,r,q,vol)
                call measure(i,spot,strike,t,r,q,vol,.false.,[exact%price,exact%delta,exact%gamma,vol])
            end do
        end do
    end do
    group = 2
    open(newunit=u,file='fixtures/cash_quantlib_1_41.csv',action='read',status='old')
    read(u,'(a)') header
    do
        read(u,*,iostat=ios) side,early,spot,strike,t,r,q,vol,n,times(1),amounts(1),times(2),amounts(2),ref(:3)
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'cash benchmark input'
        if (early == 0) cycle
        ref(4) = vol
        call make_cash_dividends(times(:n),amounts(:n),schedule,ios)
        if (ios /= qf_ok) error stop 'cash benchmark schedule'
        call measure(side,spot,strike,t,r,q,vol,.true.,ref,schedule)
    end do
    close(u)
    write(*,'(a,2(i0,1x))') 'Space/time steps on either grid: ',space_steps,time_steps
    do group = 1,2
        if (group == 1) print '(a)', 'Short European, analytic Black-Scholes references'
        if (group == 2) print '(a)', 'American cash dividends, QuantLib 1.41 references'
        write(*,'(a,i0,a,i0)') 'Price/Greek pairs: ', counts(group), '; comparable IV pairs: ',iv_counts(group)
        print '(a)', 'Metric | mean abs. error (uniform, concentrated) | worst (uniform, concentrated) | concentrated wins'
        do j = 1,4
            n = counts(group)
            if (j == 4) n = iv_counts(group)
            write(*,'(a,4(1x,es12.4),1x,i0)') name(j),totals(group,:,j)/max(1,n),worst(group,:,j),wins(group,j)
        end do
    end do
    write(*,'(a,2(f8.3,1x))') 'Total CPU seconds (uniform, concentrated): ',elapsed
contains
    subroutine measure(side,s,k,t,r,q,vol,american,expected,dividends)
        integer, intent(in) :: side
        real(dp), intent(in) :: s,k,t,r,q,vol,expected(4)
        logical, intent(in) :: american
        type(cash_dividends), intent(in), optional :: dividends
        type(fd_result) :: value(2)
        type(fd_iv_result) :: fit(2)
        real(dp) :: errors(2,4)
        integer :: mode,metric,jmax

        do mode = 1,2
            call cpu_time(start)
            value(mode) = finite_difference_price(side,s,k,t,r,q,vol,space_steps,time_steps,american, &
                dividends=dividends,concentrated=mode == 2)
            fit(mode) = fd_implied_vol(side,s,k,t,r,q,expected(1),space_steps,time_steps,american, &
                dividends=dividends,concentrated=mode == 2)
            call cpu_time(finish)
            elapsed(mode) = elapsed(mode)+finish-start
        end do
        if (any(value%status /= qf_ok)) error stop 'benchmark price failed'
        counts(group) = counts(group)+1
        errors(:,1) = abs(value%price-expected(1))
        errors(:,2) = abs(value%delta-expected(2))
        errors(:,3) = abs(value%gamma-expected(3))
        jmax = 3
        if (all(fit%status == qf_ok)) then
            iv_counts(group) = iv_counts(group)+1
            errors(:,4) = abs(fit%vol-expected(4))
            jmax = 4
        end if
        do metric = 1,jmax
            totals(group,:,metric) = totals(group,:,metric)+errors(:,metric)
            worst(group,:,metric) = max(worst(group,:,metric),errors(:,metric))
            if (errors(2,metric) < errors(1,metric)) wins(group,metric) = wins(group,metric)+1
        end do
    end subroutine measure

    pure function name(i) result(label)
        integer, intent(in) :: i
        character(5) :: label
        character(5), parameter :: labels(4) = ['Price','Delta','Gamma','IV   ']
        label = labels(i)
    end function name
end program fd_mesh_benchmark
