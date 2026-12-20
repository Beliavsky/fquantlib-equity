! RISVIX step 1: fit the rough instantaneous squared VIX term structure
! (qf_risvix) and its Markovian special case alpha = 1 to daily VIX indices.
!
!   risvix_term_fit prices.csv [start_date [end_date [series.csv]]]
!
! prices.csv has a Date column (YYYY-MM-DD) first and columns VIX9D, VIX,
! VIX3M, VIX6M and optionally VIX1Y (case ignored, a leading ^ allowed),
! with horizons 9, 30, 93, 183 and 365 calendar days. Dates with any
! horizon missing are skipped. Dates are inclusive bounds (default: all).
! Prints the common parameters, the level, slope and curvature MSE of both
! models (VIX points; slopes and curvatures per year and per year squared)
! and the reduction from alpha = 1, on all dates and on dates with VIX >= 25,
! then the level MSE with alpha held on a grid (the profile in alpha).
! series.csv gets, per date, the observed and fitted VIX and both models'
! states (V, theta) as volatilities in points, 100 sqrt.
program risvix_term_fit_cli
    use, intrinsic :: iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_risvix, only: risvix_term_fit_result, risvix_term_fit, risvix_curve_mse
    implicit none
    character(len=*), parameter :: names(5) = ['VIX9D', 'VIX  ', 'VIX3M', 'VIX6M', 'VIX1Y']
    real(dp), parameter :: days(5) = [9.0_dp, 30.0_dp, 93.0_dp, 183.0_dp, 365.0_dp]
    character(len=1024) :: file, sfile
    character(len=10) :: d0, d1
    character(len=10), allocatable :: dates(:)
    real(dp), allocatable :: vix(:,:), tau(:)
    integer, allocatable :: col(:)
    type(risvix_term_fit_result) :: rough, lzz
    logical, allocatable :: high(:)
    integer :: nh, nd, i, u

    if (command_argument_count() < 1) error stop 'usage: risvix_term_fit prices.csv [start_date [end_date [series.csv]]]'
    call get_command_argument(1, file)
    d0 = '0000-00-00'
    d1 = '9999-99-99'
    sfile = ''
    if (command_argument_count() >= 2) call get_command_argument(2, d0)
    if (command_argument_count() >= 3) call get_command_argument(3, d1)
    if (command_argument_count() >= 4) call get_command_argument(4, sfile)
    call read_panel()
    nh = size(col)
    nd = size(dates)
    if (nd < 2) error stop 'fewer than two complete dates'
    write(output_unit, '(a,i0,a,a,a,a,a,*(1x,a))') 'dates ', nd, ' from ', dates(1), ' to ', dates(nd), &
        '; horizons', (trim(names(col(i))), i = 1, nh), ''
    rough = risvix_term_fit(vix, tau)
    lzz = risvix_term_fit(vix, tau, fix_alpha=1.0_dp)
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'model,alpha,H,kappa,status,evaluations'
    write(output_unit, '(a,",",f8.5,",",f8.5,",",f10.5,",",i0,",",i0)') 'risvix', rough%alpha, rough%alpha - 0.5_dp, &
        rough%kappa, rough%status, rough%evaluations
    write(output_unit, '(a,",",f8.5,",",f8.5,",",f10.5,",",i0,",",i0)') 'markov', lzz%alpha, lzz%alpha - 0.5_dp, &
        lzz%kappa, lzz%status, lzz%evaluations
    high = vix(:, min(2, nh)) >= 25
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'sample,dates,metric,risvix_mse,markov_mse,reduction_pct'
    call report('all', [(.true., i = 1, nd)])
    call report('vix_ge_25', high)
    call alpha_profile()
    if (len_trim(sfile) > 0) call write_series()
contains
    ! Level MSE with alpha held on a grid (kappa and the states refitted).
    subroutine alpha_profile()
        real(dp), parameter :: grid(8) = [0.55_dp, 0.6_dp, 0.7_dp, 0.8_dp, 0.85_dp, 0.9_dp, 0.95_dp, 1.0_dp]
        type(risvix_term_fit_result) :: f
        integer :: k

        write(output_unit, '(/,a)') 'alpha_profile,alpha,kappa,level_mse'
        do k = 1, size(grid)
            f = risvix_term_fit(vix, tau, fix_alpha=grid(k))
            write(output_unit, '(a,",",f6.3,",",f10.5,",",es12.5)') 'profile', grid(k), f%kappa, f%mse(1)
        end do
    end subroutine alpha_profile

    subroutine report(label, mask)
        character(*), intent(in) :: label
        logical, intent(in) :: mask(:)
        character(len=*), parameter :: metric(3) = ['level    ', 'slope    ', 'curvature']
        real(dp) :: a(3), b(3)
        integer :: k, n

        n = count(mask)
        if (n == 0) return
        a = risvix_curve_mse(tau, pack_rows(vix, mask), pack_rows(rough%fitted, mask))
        b = risvix_curve_mse(tau, pack_rows(vix, mask), pack_rows(lzz%fitted, mask))
        do k = 1, 3
            write(output_unit, '(a,",",i0,",",a,3(",",es12.5))') label, n, trim(metric(k)), a(k), b(k), &
                100*(1 - a(k)/b(k))
        end do
    end subroutine report

    pure function pack_rows(x, mask) result(y)
        real(dp), intent(in) :: x(:,:)
        logical, intent(in) :: mask(:)
        real(dp) :: y(count(mask), size(x, 2))
        integer :: j

        do j = 1, size(x, 2)
            y(:,j) = pack(x(:,j), mask)
        end do
    end function pack_rows

    subroutine write_series()
        integer :: j

        open(newunit=u, file=trim(sfile), status='replace', action='write')
        write(u, '(a)', advance='no') 'Date'
        do j = 1, nh
            write(u, '(5a)', advance='no') ',', trim(names(col_name(j))), ',', trim(names(col_name(j))), '_risvix'
        end do
        do j = 1, nh
            write(u, '(3a)', advance='no') ',', trim(names(col_name(j))), '_markov'
        end do
        write(u, '(a)') ',V_risvix,theta_risvix,V_markov,theta_markov'
        do i = 1, nd
            write(u, '(a,*(",",f0.4))') dates(i), (vix(i,j), rough%fitted(i,j), j = 1, nh), lzz%fitted(i,:), &
                100*sqrt(rough%v(i)), 100*sqrt(rough%theta(i)), 100*sqrt(lzz%v(i)), 100*sqrt(lzz%theta(i))
        end do
        close(u)
        write(output_unit, '(/,a,a)') 'series written to ', trim(sfile)
    end subroutine write_series

    integer function col_name(j)
        integer, intent(in) :: j

        col_name = col(j)
    end function col_name

    ! Reads the panel; col(j) indexes names for horizon j (increasing tau).
    subroutine read_panel()
        character(len=8000) :: row
        character(len=64) :: f(200), h
        integer :: nf, io, k, j, pos(5), n, cap
        real(dp) :: val(5)
        logical :: good

        open(newunit=u, file=trim(file), status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the prices file'
        read(u, '(a)', iostat=io) row
        if (io /= 0) error stop 'empty prices file'
        call fields(row, f, nf)
        pos = 0
        do k = 2, nf
            h = upper(adjustl(f(k)))
            if (h(1:1) == '^') h = h(2:)
            do j = 1, 5
                if (trim(h) == trim(names(j))) pos(j) = k
            end do
        end do
        if (any(pos(1:4) == 0)) error stop 'need columns VIX9D, VIX, VIX3M and VIX6M'
        col = pack([(j, j = 1, 5)], pos > 0)
        tau = days(col)/365
        cap = 0
        do
            read(u, '(a)', iostat=io) row
            if (io /= 0) exit
            cap = cap + 1
        end do
        rewind(u)
        read(u, '(a)') row
        allocate(dates(max(cap, 1)), vix(max(cap, 1), size(col)))
        n = 0
        do
            read(u, '(a)', iostat=io) row
            if (io /= 0) exit
            call fields(row, f, nf)
            if (nf < maxval(pos)) cycle
            if (f(1)(1:10) < d0 .or. f(1)(1:10) > d1) cycle
            good = .true.
            do j = 1, size(col)
                read(f(pos(col(j))), *, iostat=io) val(j)
                if (io /= 0 .or. len_trim(f(pos(col(j)))) == 0) good = .false.
                if (good) good = val(j) > 0
            end do
            if (.not. good) cycle
            n = n + 1
            dates(n) = f(1)(1:10)
            vix(n,:) = val(1:size(col))
        end do
        close(u)
        dates = dates(1:n)
        vix = vix(1:n,:)
    end subroutine read_panel

    pure function upper(s) result(t)
        character(*), intent(in) :: s
        character(len=len(s)) :: t
        integer :: k

        t = s
        do k = 1, len(s)
            if (t(k:k) >= 'a' .and. t(k:k) <= 'z') t(k:k) = achar(iachar(t(k:k)) - 32)
        end do
    end function upper

    pure subroutine fields(row, f, nf)
        character(*), intent(in) :: row
        character(len=64), intent(out) :: f(:)
        integer, intent(out) :: nf
        integer :: a, k

        nf = 0
        a = 1
        f = ''
        do k = 1, len_trim(row) + 1
            if (k > len_trim(row) .or. row(min(k, len(row)):min(k, len(row))) == ',') then
                if (nf < size(f)) then
                    nf = nf + 1
                    f(nf) = row(a:k-1)
                end if
                a = k + 1
            end if
        end do
    end subroutine fields
end program risvix_term_fit_cli
