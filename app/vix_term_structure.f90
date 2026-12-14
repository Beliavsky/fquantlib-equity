! VIX futures term structure from SPX strips and VIX options. Input:
!   valuation YYYY-MM-DD minutes_after_midnight_ET     (minutes may be fractional)
!   holidays n   then n ISO dates
!   spx n        then per expiry: YYYY-MM-DD am|pm rate nstrikes,
!                rows: strike call_bid call_ask put_bid put_ask   (NaN for null)
!   vix n        then per contract: YYYY-MM rate quoted_futures nstrikes,
!                rows: strike call put   (VIX option present values; quoted may be NaN)
! Output: an SPX term CSV, a blank line, then the VIX curve CSV.
program vix_term_structure
    use iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp
    use qf_dates, only: iso_day, valid_day
    use qf_vix, only: vix_term_result, vix_term, vix_years
    use qf_vix_term, only: vix_curve_point, vix_curve_point_from_quotes, vix_expiry_day, vix_minutes, &
        vix_iso_text, vix_am_minute, vix_pm_minute
    implicit none
    character(len=16) :: word
    character(len=10) :: date_text
    character(len=7) :: month_text
    character(len=2) :: clock
    real(dp) :: val_minute, rate, quoted, minutes
    real(dp), allocatable :: t_spx(:), var_spx(:), k(:), cb(:), ca(:), pb(:), pa(:)
    integer, allocatable :: holidays(:), spx_day(:)
    character(len=2), allocatable :: spx_clock(:)
    real(dp), allocatable :: spx_rate(:)
    type(vix_term_result), allocatable :: terms(:)
    type(vix_curve_point) :: pt
    integer :: val_day, n, i, j, m, io, year, month, day, expiry_minute

    read(input_unit, *, iostat=io) word, date_text, val_minute
    if (io /= 0 .or. word /= 'valuation') error stop 'expected: valuation YYYY-MM-DD minutes'
    val_day = iso_day(date_text)
    if (.not. valid_day(val_day) .or. val_minute < 0 .or. val_minute >= 1440) error stop 'invalid valuation time'

    read(input_unit, *, iostat=io) word, n
    if (io /= 0 .or. word /= 'holidays' .or. n < 0 .or. n > 10000) error stop 'expected: holidays n'
    allocate(holidays(n))
    do i = 1, n
        read(input_unit, *, iostat=io) date_text
        if (io /= 0) error stop 'expected a holiday date'
        holidays(i) = iso_day(date_text)
        if (.not. valid_day(holidays(i))) error stop 'invalid holiday date'
    end do

    read(input_unit, *, iostat=io) word, n
    if (io /= 0 .or. word /= 'spx' .or. n < 1 .or. n > 1000) error stop 'expected: spx n'
    allocate(t_spx(n), var_spx(n), terms(n), spx_day(n), spx_clock(n), spx_rate(n))
    do i = 1, n
        read(input_unit, *, iostat=io) date_text, clock, spx_rate(i), m
        if (io /= 0 .or. m < 3 .or. m > 100000) error stop 'expected: YYYY-MM-DD am|pm rate nstrikes'
        spx_day(i) = iso_day(date_text)
        if (.not. valid_day(spx_day(i))) error stop 'invalid SPX expiry date'
        spx_clock(i) = clock
        select case (clock)
        case ('am')
            expiry_minute = vix_am_minute
        case ('pm')
            expiry_minute = vix_pm_minute
        case default
            error stop 'SPX settlement must be am or pm'
        end select
        allocate(k(m), cb(m), ca(m), pb(m), pa(m))
        do j = 1, m
            read(input_unit, *, iostat=io) k(j), cb(j), ca(j), pb(j), pa(j)
            if (io /= 0) error stop 'expected: strike call_bid call_ask put_bid put_ask'
        end do
        minutes = vix_minutes(val_day, val_minute, spx_day(i), expiry_minute)
        t_spx(i) = vix_years(minutes)
        terms(i) = vix_term(t_spx(i), spx_rate(i), k, cb, ca, pb, pa)
        var_spx(i) = terms(i)%variance
        deallocate(k, cb, ca, pb, pa)
    end do
    write(output_unit, '(a)') 'spx_expiry,settle,years,status,forward,k0,n_put,n_call,variance,index'
    do i = 1, n
        write(output_unit, '(a,",",a,",",es24.16e3,",",i0,2(",",es24.16e3),2(",",i0),2(",",es24.16e3))') &
            vix_iso_text(spx_day(i)), spx_clock(i), t_spx(i), terms(i)%status, terms(i)%forward, terms(i)%k0, &
            terms(i)%n_put, terms(i)%n_call, terms(i)%variance, terms(i)%index
    end do
    if (any(terms%status /= 0)) error stop 'an SPX term could not be calculated'

    read(input_unit, *, iostat=io) word, n
    if (io /= 0 .or. word /= 'vix' .or. n < 1 .or. n > 1000) error stop 'expected: vix n'
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'contract,expiry,years,status,forward_variance,upper_bound,price,parity_forward,' // &
        'quoted,replication_gap,parity_gap,vix_variance'
    do i = 1, n
        read(input_unit, *, iostat=io) month_text, rate, quoted, m
        if (io /= 0 .or. m < 2 .or. m > 100000) error stop 'expected: YYYY-MM rate quoted_futures nstrikes'
        read(month_text, '(i4,1x,i2)', iostat=io) year, month
        if (io /= 0 .or. month_text(5:5) /= '-') error stop 'contract month must be YYYY-MM'
        day = vix_expiry_day(year, month, holidays)
        if (.not. valid_day(day)) error stop 'invalid contract month'
        allocate(k(m), cb(m), pb(m))
        do j = 1, m
            read(input_unit, *, iostat=io) k(j), cb(j), pb(j)
            if (io /= 0) error stop 'expected: strike call put'
        end do
        minutes = vix_minutes(val_day, val_minute, day, vix_am_minute)
        pt = vix_curve_point_from_quotes(day, vix_years(minutes), t_spx, var_spx, rate, k, cb, pb, quoted)
        write(output_unit, '(a,",",a,",",es24.16e3,",",i0,8(",",es24.16e3))') month_text, vix_iso_text(day), &
            pt%maturity, pt%status, pt%forward_variance, pt%replication%upper_bound, pt%replication%price, &
            pt%replication%parity_forward, pt%quoted, pt%replication_gap, pt%parity_gap, pt%replication%vix_variance
        deallocate(k, cb, pb)
    end do
end program vix_term_structure
