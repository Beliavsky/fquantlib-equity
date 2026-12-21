! Fit static terminal distributions (qf_terminal_dist) to option quotes, one
! expiry at a time, with the mean held at the forward: each family symmetric
! and two-piece skewed, ranked by the RMSE of Black implied vols.
!
!   terminal_dist_fit [detail] < input
!
! Input (free format):
!   families all | name name ...     (names as printed: normal student_t ...)
!   truncate 0 | 1                   (optional, default 1: also fit the log
!                                     families with Z truncated on the right;
!                                     log_student_t is always truncated,
!                                     log_t_ged never)
!   slices n
!   maturity rate forward nstrikes   (n times)
!   side strike price                (nstrikes times; side 1 call, -1 put)
! Shapes (Student t nu, GED power) are fitted. Output per slice: family,
! skewed (0/1), truncated (0/1), loc, scale, shape, power (the right-tail GED
! power of log_t_ged, 0 otherwise), skew, upper (truncation
! point of Z) and cap (the largest terminal price over the forward), the
! mean, std, skewness and excess kurtosis of the fitted terminal price,
! implied vol RMSE in vol points and price RMSE. With the argument detail, the quotes and model vols of the best
! symmetric and best skewed fits follow.
program terminal_dist_fit
    use, intrinsic :: iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp, iv_result, bsm_implied_vol
    use qf_terminal_dist
    implicit none
    type(td_slice), allocatable :: sl(:)
    type(td_fit_result) :: fit(td_families, 0:1, 0:1)
    logical :: use_family(td_families), detail, do_trunc
    character(len=512) :: line
    character(len=32) :: word, names(td_families)
    integer :: io, n, i, j, f, g, m, nw, best(0:1), bestc(0:1), c, c0, c1
    real(dp) :: mn, sd, sk, ku, df, mp, cap
    type(iv_result) :: ivq, ivm

    detail = .false.
    if (command_argument_count() >= 1) then
        call get_command_argument(1, word)
        detail = trim(word) == 'detail'
    end if
    read(input_unit, '(a)', iostat=io) line
    if (io /= 0) error stop 'expected: families all | names'
    names = ''
    read(line, *, iostat=io) word
    if (word /= 'families') error stop 'expected: families all | names'
    nw = 0
    do i = 1, td_families + 1
        read(line, *, iostat=io) word, names(1:i)
        if (io /= 0) exit
        nw = i
        if (i == td_families) exit
    end do
    if (nw < 1) error stop 'families: give all or at least one name'
    use_family = .false.
    do i = 1, nw
        if (names(i) == 'all') then
            use_family = .true.
        else
            f = td_family(names(i))
            if (f == 0) error stop 'unknown family name'
            use_family(f) = .true.
        end if
    end do
    do_trunc = .true.
    read(input_unit, '(a)', iostat=io) line
    read(line, *, iostat=io) word
    if (word == 'truncate') then
        read(line, *, iostat=io) word, m
        if (io /= 0) error stop 'expected: truncate 0 | 1'
        do_trunc = m /= 0
    else
        backspace(input_unit)
    end if
    read(input_unit, *, iostat=io) word, n
    if (io /= 0 .or. word /= 'slices' .or. n < 1) error stop 'expected: slices n'
    allocate(sl(n))
    do i = 1, n
        read(input_unit, *, iostat=io) sl(i)%maturity, sl(i)%rate, sl(i)%forward, m
        if (io /= 0 .or. m < 1) error stop 'expected: maturity rate forward nstrikes'
        allocate(sl(i)%side(m), sl(i)%strike(m), sl(i)%price(m))
        do j = 1, m
            read(input_unit, *, iostat=io) sl(i)%side(j), sl(i)%strike(j), sl(i)%price(j)
            if (io /= 0) error stop 'expected: side strike price'
        end do
    end do
    do i = 1, n
        write(output_unit, '(/,a,i0,a,f8.5,a,f0.4,a,i0,a)') 'slice ', i, ': maturity ', sl(i)%maturity, ', forward ', &
            sl(i)%forward, ', ', size(sl(i)%strike), ' options'
        write(output_unit, '(a)') 'family,skewed,truncated,loc,scale,shape,power,skew,upper,cap,mean,std,skewness,'// &
            'excess_kurtosis,vol_rmse_points,price_rmse,evaluations,status'
        best = 0
        bestc = 0
        do f = 1, td_families
            if (.not. use_family(f)) cycle
            c0 = 0
            c1 = 0
            if (td_is_log(f) .and. do_trunc .and. f /= td_logtged) c1 = 1
            if (f == td_logstudent) then
                c0 = 1
                c1 = 1
            end if
            do c = c0, c1
                do g = 0, 1
                    fit(f, g, c) = td_fit(f, sl(i), .true., g == 1, truncate=c == 1)
                    call td_moments(fit(f, g, c)%dist, mn, sd, sk, ku)
                    cap = 0
                    if (c == 1) cap = exp(min(fit(f, g, c)%dist%loc + fit(f, g, c)%dist%scale*fit(f, g, c)%dist%upper &
                        - log(sl(i)%forward), 700.0_dp))
                    write(output_unit, '(a,2(",",i0),",",es13.6,",",es13.6,",",f0.4,",",f0.4,",",f0.4,",",es11.4,",",es10.3,'// &
                        '4(",",es12.4),",",f0.4,",",es10.3,",",i0,",",i0)') td_name(f), g, c, fit(f, g, c)%dist%loc, &
                        fit(f, g, c)%dist%scale, fit(f, g, c)%dist%shape, fit(f, g, c)%dist%shape2, fit(f, g, c)%dist%skew, &
                        merge(fit(f, g, c)%dist%upper, 0.0_dp, c == 1), cap, mn, sd, sk, ku, 100*fit(f, g, c)%rmse_vol, &
                        fit(f, g, c)%rmse_price, fit(f, g, c)%evaluations, fit(f, g, c)%status
                    if (best(g) == 0) then
                        best(g) = f
                        bestc(g) = c
                    else if (fit(f, g, c)%rmse_vol < fit(best(g), g, bestc(g))%rmse_vol) then
                        best(g) = f
                        bestc(g) = c
                    end if
                end do
            end do
        end do
        write(output_unit, '(a,a,a,a,f0.3,a,a,a,a,f0.3,a)') 'best symmetric: ', td_name(best(0)), &
            trim(merge(' truncated', '          ', bestc(0) == 1)), ' (', 100*fit(best(0), 0, bestc(0))%rmse_vol, &
            ' points); best skewed: ', td_name(best(1)), trim(merge(' truncated', '          ', bestc(1) == 1)), ' (', &
            100*fit(best(1), 1, bestc(1))%rmse_vol, ' points)'
        if (.not. detail) cycle
        df = exp(-sl(i)%rate*sl(i)%maturity)
        write(output_unit, '(a)') 'side,strike,quote,quote_vol,'//td_name(best(0))//'_vol,'//td_name(best(1))//'_skewed_vol'
        do j = 1, size(sl(i)%strike)
            ivq = bsm_implied_vol(sl(i)%side(j), sl(i)%forward, sl(i)%strike(j), sl(i)%maturity, sl(i)%rate, &
                sl(i)%rate, sl(i)%price(j))
            write(output_unit, '(i0,",",f0.4,",",f0.4,",",f0.5)', advance='no') sl(i)%side(j), sl(i)%strike(j), &
                sl(i)%price(j), ivq%vol
            do g = 0, 1
                mp = td_price(sl(i)%side(j), fit(best(g), g, bestc(g))%dist, sl(i)%strike(j), df)
                ivm = bsm_implied_vol(sl(i)%side(j), sl(i)%forward, sl(i)%strike(j), sl(i)%maturity, sl(i)%rate, &
                    sl(i)%rate, mp)
                write(output_unit, '(",",f0.5)', advance='no') ivm%vol
            end do
            write(output_unit, *)
        end do
    end do
end program terminal_dist_fit
