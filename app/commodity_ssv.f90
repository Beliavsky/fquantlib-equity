! Seasonal stochastic volatility (Arismendi, Back, Prokopczuk, Paschke and
! Rudolf, SSRN 1879109; qf_ssv) fitted to a daily futures return series,
! with the non-seasonal Heston model (SV) as the nested alternative.
!
! usage: commodity_ssv --panel FILE | --rv FILE [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!            [--min-bars N] [--no-se]
!
! --panel: a futures_panel.py file with two consecutive nearbies (e.g. 6
!   and 7 for natural gas, 3 and 4 for corn, as in the paper); the series is
!   the first nearby, with daily log returns taken on the same contract (on
!   a roll day the previous day's second nearby), so roll gaps are removed.
! --rv: a realized-variance file (date, contract, ret, ..., nbars, rv, ...);
!   days with fewer than --min-bars intraday bars (default 50) are dropped.
!   Fits SV and SSV on returns alone and with ln RV as a measurement of
!   ln(V Delta), and prints mean annualized RV by calendar month.
!
! Prints the estimates (sandwich standard errors unless --no-se), the
! likelihood-ratio test of eta = 0 (2 degrees of freedom: a and b), eta and
! zeta, the dates of the seasonal peak and trough and the range of the
! long-run volatility sqrt(theta(t)); then, as an illustration of the option
! formula with lambda = 0, Black implied volatilities of at-the-money
! options on 1 January after the sample, V(0) = theta(1 January), by expiry
! month under SV and SSV, and the smile (strikes 0.8 to 1.2) at 3, 6 and 9
! months.
program commodity_ssv
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    use qf_equity, only: dp, qf_call, bsm_implied_vol, iv_result
    use qf_ssv
    implicit none
    character(len=512) :: arg, path
    character(len=10) :: first, last
    character(len=10), allocatable :: dates(:)
    logical :: rvmode, no_se
    integer :: na, i, minbars
    type(ssv_data) :: d
    type(ssv_result) :: sv, ssv, svr, ssvr

    path = ''
    rvmode = .false.
    no_se = .false.
    first = '0000-00-00'
    last = '9999-99-99'
    minbars = 50
    na = command_argument_count()
    i = 1
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--panel')
            call get_command_argument(i + 1, path)
        case ('--rv')
            call get_command_argument(i + 1, path)
            rvmode = .true.
        case ('--start')
            call get_command_argument(i + 1, first)
        case ('--end')
            call get_command_argument(i + 1, last)
        case ('--min-bars')
            call get_command_argument(i + 1, arg)
            read(arg, *) minbars
        case ('--no-se')
            no_se = .true.
            i = i + 1
            cycle
        case default
            write(error_unit, '(a)') 'usage: commodity_ssv --panel FILE | --rv FILE [--start D] [--end D] '// &
                '[--min-bars N] [--no-se]'
            error stop 1
        end select
        i = i + 2
    end do
    if (len_trim(path) == 0) error stop 'give --panel or --rv'
    if (rvmode) then
        call read_rv(trim(path))
    else
        call read_panel(trim(path))
    end if
    write(output_unit, '(3a,i0,5a)') 'series ', trim(path), ': ', d%n, ' returns, ', dates(1), ' to ', dates(d%n), &
        merge(' (with realized variance)', '                         ', rvmode)
    write(output_unit, '(a,f8.4)') 'annualized volatility of the returns ', sqrt(sum(d%r(2:)**2)/((d%n - 1)*ssv_delta))
    flush(output_unit)

    call fit_pair(.false., sv, ssv)
    if (rvmode) then
        call monthly_rv()
        call fit_pair(.true., svr, ssvr)
        call options(svr, ssvr)
    else
        call options(sv, ssv)
    end if

contains

    subroutine fit_pair(use_rv, a, b)
        logical, intent(in) :: use_rv
        type(ssv_result), intent(out) :: a, b
        type(ssv_params) :: s0, st(3)
        real(dp) :: lr

        s0%theta = sum(d%r(2:)**2)/((d%n - 1)*ssv_delta)
        s0%kappa = 3
        s0%sigma = 0.6_dp
        s0%rho = 0
        if (use_rv) then
            s0 = sv%p
            s0%rvc = sum(log(max(d%rv(2:), 1.0e-12_dp)) - log(s0%theta*ssv_delta))/(d%n - 1)
            s0%rvs = 0.6_dp
        end if
        call ssv_fit(d, [s0], .false., use_rv, a, no_se)
        call report(a, 'SV', use_rv)
        st = a%p
        st(1)%a = 0.15_dp
        st(2)%b = 0.15_dp
        st(3)%b = -0.15_dp
        if (use_rv) then
            st(1) = ssv%p
            st(1)%rvc = a%p%rvc
            st(1)%rvs = a%p%rvs
        end if
        call ssv_fit(d, st, .true., use_rv, b, no_se)
        call report(b, 'SSV', use_rv)
        lr = 2*(b%loglik - a%loglik)
        write(output_unit, '(/,a,a,f10.2,a)') 'likelihood-ratio test of eta = 0', &
            merge(' (returns and RV)', ' (returns)       ', use_rv), lr, '   (2 df: 5 percent 5.99, 1 percent 9.21)'
        flush(output_unit)
    end subroutine fit_pair

    subroutine report(r, label, use_rv)
        type(ssv_result), intent(in) :: r
        character(len=*), intent(in) :: label
        logical, intent(in) :: use_rv
        real(dp) :: eta, zeta, tpk, ttr
        integer :: i

        write(output_unit, '(/,3a,f12.2,a,i0,a,l1)') 'model ', label, merge(' with RV', '        ', use_rv), r%loglik, &
            ', iterations ', r%iterations, ', converged ', r%converged
        write(output_unit, '(a)') '   parameter    estimate      s.e.'
        do i = 1, size(r%value)
            write(output_unit, '(3x,a8,2f12.5)') r%names(i), r%value(i), r%se(i)
        end do
        write(output_unit, '(a,f7.3)') '   long-run volatility sqrt(theta) ', sqrt(r%p%theta)
        call ssv_eta_zeta(r%p, eta, zeta)
        if (eta > 0) then
            tpk = modulo(0.25_dp - zeta, 1.0_dp)
            ttr = modulo(0.75_dp - zeta, 1.0_dp)
            write(output_unit, '(a,f7.4,a,f7.4,a,a,a,a,a,f6.3,a,f6.3)') '   eta ', eta, '  zeta ', zeta, &
                '; long-run variance peaks ', day_of_year(tpk), ', bottoms ', day_of_year(ttr), &
                '; long-run volatility ', sqrt(r%p%theta*exp(-eta)), ' to ', sqrt(r%p%theta*exp(eta))
        end if
    end subroutine report

    function day_of_year(f) result(s)
        real(dp), intent(in) :: f
        character(len=6) :: s
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', &
            'Oct', 'Nov', 'Dec']
        integer, parameter :: cum(13) = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365]
        integer :: dd, m
        dd = int(f*365) + 1
        m = 1
        do while (dd > cum(m + 1))
            m = m + 1
        end do
        write(s, '(a3,1x,i2)') mon(m), dd - cum(m)
    end function day_of_year

    ! mean annualized RV by calendar month against theta(t) at mid-month
    subroutine monthly_rv()
        real(dp) :: s(12)
        integer :: c(12), k, m

        s = 0
        c = 0
        do k = 2, d%n
            read(dates(k)(6:7), *) m
            s(m) = s(m) + d%rv(k)/ssv_delta
            c(m) = c(m) + 1
        end do
        write(output_unit, '(/,a)') 'mean annualized realized variance (and its square root) by calendar month'
        do m = 1, 12
            if (c(m) > 0) write(output_unit, '(3x,i2,i6,2f9.4)') m, c(m), s(m)/c(m), sqrt(s(m)/c(m))
        end do
    end subroutine monthly_rv

    ! Black implied volatilities under the fitted models (lambda = 0)
    subroutine options(a, b)
        type(ssv_result), intent(in) :: a, b
        real(dp) :: t0, tau, va, vb, ka(5), cva, cvb
        integer :: m, j, y
        type(iv_result) :: iv

        read(dates(d%n)(1:4), *) y
        t0 = y + 1
        ka = [0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.2_dp]
        write(output_unit, '(/,a,i0,a)') 'at-the-money Black implied volatility on 1 January ', y + 1, &
            ', V(0) = theta(1 January), lambda = 0'
        write(output_unit, '(a)') '   expiry (months)      SV     SSV'
        do m = 1, 12
            tau = m/12.0_dp
            cva = ssv_option(a%p, qf_call, 1.0_dp, 1.0_dp, 1.0_dp, ssv_theta(a%p, t0), t0, tau)
            cvb = ssv_option(b%p, qf_call, 1.0_dp, 1.0_dp, 1.0_dp, ssv_theta(b%p, t0), t0, tau)
            iv = bsm_implied_vol(qf_call, 1.0_dp, 1.0_dp, tau, 0.0_dp, 0.0_dp, cva)
            va = iv%vol
            iv = bsm_implied_vol(qf_call, 1.0_dp, 1.0_dp, tau, 0.0_dp, 0.0_dp, cvb)
            vb = iv%vol
            write(output_unit, '(i12,6x,2f8.4)') m, va, vb
        end do
        write(output_unit, '(/,a)') 'smile: Black implied volatility by strike/futures, SV then SSV'
        write(output_unit, '(a,5f8.2)') '   months  model', ka
        do m = 3, 9, 3
            tau = m/12.0_dp
            write(output_unit, '(i9,a)', advance='no') m, '  SV   '
            do j = 1, 5
                cva = ssv_option(a%p, qf_call, 1.0_dp, ka(j), 1.0_dp, ssv_theta(a%p, t0), t0, tau)
                iv = bsm_implied_vol(qf_call, 1.0_dp, ka(j), tau, 0.0_dp, 0.0_dp, cva)
                write(output_unit, '(f8.4)', advance='no') iv%vol
            end do
            write(output_unit, *)
            write(output_unit, '(9x,a)', advance='no') '  SSV  '
            do j = 1, 5
                cvb = ssv_option(b%p, qf_call, 1.0_dp, ka(j), 1.0_dp, ssv_theta(b%p, t0), t0, tau)
                iv = bsm_implied_vol(qf_call, 1.0_dp, ka(j), tau, 0.0_dp, 0.0_dp, cvb)
                write(output_unit, '(f8.4)', advance='no') iv%vol
            end do
            write(output_unit, *)
        end do
    end subroutine options

    ! futures_panel.py file: date t rate (tau tdel price) x m; the series is
    ! the first contract, returns on the same contract
    subroutine read_panel(p)
        character(len=*), intent(in) :: p
        character(len=4096) :: line
        character(len=10) :: dt
        real(dp) :: t, rate, tau(2), tdel(2), f(2), pt(2), pf(2), tl
        real(dp), allocatable :: tt(:), rr(:)
        character(len=10), allocatable :: ds(:)
        integer :: u, io, n
        logical :: have

        open(newunit=u, file=p, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot read the panel'
        allocate(tt(0), rr(0), ds(0))
        have = .false.
        n = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            if (line(1:1) == '#' .or. len_trim(line) == 0) cycle
            read(line, *, iostat=io) dt, t, rate, tau(1), tdel(1), f(1), tau(2), tdel(2), f(2)
            if (io /= 0) cycle
            if (dt < first .or. dt > last) cycle
            if (.not. (f(1) > 0)) then
                have = .false.
                cycle
            end if
            if (have) then
                tl = -1
                if (abs(pt(1) - tdel(1)) < 1.0e-6_dp) tl = pf(1)
                if (abs(pt(2) - tdel(1)) < 1.0e-6_dp .and. pf(2) > 0) tl = pf(2)
                if (tl > 0) then
                    if (n == 0) then
                        tt = [tt, t - 1.0_dp/365]
                        rr = [rr, 0.0_dp]
                        ds = [ds, dt]
                        n = 1
                    end if
                    tt = [tt, t]
                    rr = [rr, log(f(1)/tl)]
                    ds = [ds, dt]
                    n = n + 1
                end if
            end if
            pt = tdel
            pf = f
            have = .true.
        end do
        close(u)
        d%n = n
        d%t = tt
        d%r = rr
        allocate(d%rv(n))
        d%rv = 0
        dates = ds
    end subroutine read_panel

    ! realized-variance csv: date,contract,ret,open,high,low,close,prev_close,volume,nbars,rv,...
    subroutine read_rv(p)
        character(len=*), intent(in) :: p
        character(len=4096) :: line
        character(len=16) :: f(11)
        real(dp), allocatable :: tt(:), rr(:), vv(:)
        character(len=10), allocatable :: ds(:)
        integer :: u, io, n, nb, k, a, b, y, mo, dd
        real(dp) :: r, rv
        integer, parameter :: cum0(12) = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]

        open(newunit=u, file=p, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot read the RV file'
        read(u, '(a)') line
        allocate(tt(0), rr(0), vv(0), ds(0))
        n = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            a = 1
            do k = 1, 11
                b = index(line(a:), ',')
                if (b == 0) then
                    f(k) = line(a:len_trim(line))
                else
                    f(k) = line(a:a + b - 2)
                    a = a + b
                end if
            end do
            if (f(1)(1:10) < first .or. f(1)(1:10) > last) cycle
            read(f(10), *, iostat=io) nb
            if (io /= 0 .or. nb < minbars) cycle
            read(f(3), *, iostat=io) r
            if (io /= 0) cycle
            read(f(11), *, iostat=io) rv
            if (io /= 0 .or. .not. (rv > 0)) cycle
            read(f(1)(1:4), *) y
            read(f(1)(6:7), *) mo
            read(f(1)(9:10), *) dd
            n = n + 1
            tt = [tt, y + (dd - 1 + cum0(mo))/365.0_dp]
            rr = [rr, r]
            vv = [vv, rv]
            ds = [ds, f(1)(1:10)]
        end do
        close(u)
        d%n = n
        d%t = tt
        d%r = rr
        d%rv = vv
        d%have_rv = .true.
        dates = ds
    end subroutine read_rv

end program commodity_ssv
