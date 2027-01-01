! Fits the two-factor Pilipovic model (qf_pilipovic: spot reverting in
! levels to a lognormal long-run level) and the Schwartz-Smith model (the
! Gaussian model of qf_ss_jump: log spot = OU + Brownian motion) to the same
! futures panel and compares them:
!   - the fits, with sandwich standard errors unless --no-se;
!   - log-likelihoods of the log prices (Pilipovic's a quasi-likelihood from
!     its exact-moment filter, Schwartz-Smith's exact), without the first
!     date, whose prior differs, with AIC, BIC and a Vuong z statistic of
!     the per-date differences;
!   - the state dependence of volatility that only Pilipovic has: dates are
!     split into quintiles of the slope ln(F_first/F_last) on the previous
!     date (and of Pilipovic's filtered ln(S/L), free of the seasonal), and
!     the realized volatility of the first contract's daily log
!     change in each quintile is set against each model's (Pilipovic's from
!     its filtered factors, Schwartz-Smith's constant in the slope);
!   - the Black implied volatilities Pilipovic gives to options on the third
!     contract, expiring when it stops trading, by Monte Carlo from the
!     filtered factors of the last date and of the date with the highest S/L.
!
! usage: commodity_pilipovic panel.txt [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!            [--seasonal] [--no-se] [--paths N]
! --seasonal adds the same delivery-month seasonal to both models; --paths
! sets the Monte Carlo pairs for the smiles (default 20000, 0 for none).
program commodity_pilipovic
    use qf_equity, only: dp, qf_call, qf_put, bsm_implied_vol, iv_result
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_ss_jump, only: ssj_params, ssj_result, ssj_fit, ssj_months
    use qf_pilipovic
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none

    character(len=512) :: path, arg
    character(len=10) :: first, last
    type(s97_panel) :: pn
    type(ssj_result) :: ss
    type(pil_result) :: pil
    integer :: na, i, npaths
    logical :: ok, seasonal, no_se
    logical, allocatable :: use(:)
    real(dp), allocatable :: state(:, :), ll(:)

    na = command_argument_count()
    if (na < 1) then
        write(error_unit, '(a)') 'usage: commodity_pilipovic panel.txt [--start D] [--end D] [--seasonal] [--no-se] ' &
            //'[--paths N]'
        error stop 1
    end if
    call get_command_argument(1, path)
    first = '0000-00-00'
    last = '9999-99-99'
    seasonal = .false.
    no_se = .false.
    npaths = 20000
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--seasonal')
            seasonal = .true.
            i = i + 1
            cycle
        case ('--no-se')
            no_se = .true.
            i = i + 1
            cycle
        case ('--start')
            call get_command_argument(i + 1, first)
        case ('--end')
            call get_command_argument(i + 1, last)
        case ('--paths')
            call get_command_argument(i + 1, arg)
            read(arg, *) npaths
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    call s97_read_panel(path, pn, ok, first, last)
    if (.not. ok) then
        write(error_unit, '(2a)') 'cannot read ', trim(path)
        error stop 1
    end if
    allocate(use(pn%m), state(2, pn%n), ll(pn%n))
    use = .true.
    write(output_unit, '(3a,i0,5a,i0,a,l1)') 'panel ', trim(path), ': ', pn%n, ' dates, ', pn%date(1), ' to ', &
        pn%date(pn%n), ', ', pn%m, ' contracts; delivery-month seasonal ', seasonal
    flush(output_unit)
    call fit_ss()
    call fit_pil()
    call pil_filter(pil%p, pn, use, ll, ok, state)
    call compare()
    call slope_vol()
    if (npaths > 0) call smiles()

contains

    subroutine fit_ss()
        type(ssj_params) :: st(3)
        integer :: j
        real(dp), parameter :: kap(3) = [0.5_dp, 1.5_dp, 4.0_dp]

        do j = 1, 3
            st(j)%seasonal = seasonal
            if (seasonal) st(j)%months = ssj_months(pn)
            allocate(st(j)%me(pn%m))
            st(j)%me = 0.005_dp
            st(j)%k = kap(j)
        end do
        call ssj_fit(pn, st, use, ss, no_se=no_se)
        write(output_unit, '(/,a,f14.2,a,i0,a,l1)') 'Schwartz-Smith: log-likelihood', ss%loglik, ', iterations ', &
            ss%iterations, ', converged ', ss%converged
        call print_values(ss%names, ss%value, ss%se, ss%p%me)
        write(output_unit, '(a,f7.2,a)') '   half-life of the short-term factor', log(2.0_dp)/ss%p%k*12, ' months'
        flush(output_unit)
    end subroutine fit_ss

    subroutine fit_pil()
        type(pil_params) :: st(4)
        integer :: j
        real(dp), parameter :: lam(3) = [0.5_dp, 1.5_dp, 4.0_dp]

        do j = 1, 4
            st(j)%seasonal = seasonal
            if (seasonal) st(j)%months = pil_months(pn)
            allocate(st(j)%me(pn%m))
            st(j)%me = 0.005_dp
            st(j)%ss = 0.5_dp
            st(j)%sl = 0.3_dp
            st(j)%rho = 0.3_dp
        end do
        do j = 1, 3
            st(j)%lam = lam(j)
        end do
        ! seeded from the Schwartz-Smith fit
        st(4)%lam = ss%p%k
        st(4)%ss = min(2.5_dp, ss%p%sx)
        st(4)%sl = min(2.5_dp, ss%p%sp)
        st(4)%rho = ss%p%rho
        st(4)%mu = ss%p%eta + 0.5_dp*ss%p%sp**2
        st(4)%mus = ss%p%mus + 0.5_dp*ss%p%sp**2
        st(4)%seas = ss%p%seas
        st(4)%me = ss%p%me
        call pil_fit(pn, st, use, pil, no_se=no_se)
        write(output_unit, '(/,a,f14.2,a,i0,a,l1)') 'Pilipovic: log-likelihood', pil%loglik, ', iterations ', &
            pil%iterations, ', converged ', pil%converged
        call print_values(pil%names, pil%value, pil%se, pil%p%me)
        write(output_unit, '(a,f7.2,a,f7.2,a)') '   half-life of S - L', log(2.0_dp)/pil%p%lam*12, &
            ' months; inverse-gamma tail index of S/L (L fixed)', 1 + 2*pil%p%lam/pil%p%ss**2, ''
        flush(output_unit)
    end subroutine fit_pil

    subroutine print_values(names, value, se, me)
        character(len=*), intent(in) :: names(:)
        real(dp), intent(in) :: value(:), se(:), me(:)
        integer :: j
        write(output_unit, '(a)') '   parameter    estimate     s.e.'
        do j = 1, size(value)
            if (names(j)(1:3) == 'me_') cycle
            write(output_unit, '(3x,a8,2f12.5)') names(j), value(j), se(j)
        end do
        write(output_unit, '(a)', advance='no') '   measurement s.d. by contract:'
        do j = 1, size(me)
            write(output_unit, '(f8.4)', advance='no') me(j)
        end do
        write(output_unit, '(a)') ''
    end subroutine print_values

    subroutine compare()
        real(dp), allocatable :: d(:)
        real(dp) :: m, s, l1, l2
        integer :: n, nobs, k1, k2

        d = pil%lldate(2:) - ss%lldate(2:)
        n = size(d)
        m = sum(d)/n
        s = sqrt(sum((d - m)**2)/(n - 1))
        l1 = sum(ss%lldate(2:))
        l2 = sum(pil%lldate(2:))
        k1 = size(ss%value)
        k2 = size(pil%value)
        nobs = count(.not. ieee_is_nan(pn%y(2:, :)))
        write(output_unit, '(/,a)') 'comparison (log prices, without the first date)'
        write(output_unit, '(a)') '   model             log-lik  param          AIC          BIC'
        write(output_unit, '(3x,a,f14.2,i7,2f13.2)') 'Schwartz-Smith', l1, k1, -2*l1 + 2*k1, -2*l1 + k1*log(real(nobs, dp))
        write(output_unit, '(3x,a,f14.2,i7,2f13.2)') 'Pilipovic     ', l2, k2, -2*l2 + 2*k2, -2*l2 + k2*log(real(nobs, dp))
        write(output_unit, '(a,f10.2,a,f7.2,a)') '   Pilipovic - Schwartz-Smith:', l2 - l1, ', Vuong z', &
            sqrt(real(n, dp))*m/s, ' (> 0 favours Pilipovic)'
    end subroutine compare

    ! realized and model volatility of the first contract by quintile of the
    ! raw slope and of Pilipovic's filtered ln(S/L), which is free of the
    ! delivery-month seasonal
    subroutine slope_vol()
        real(dp), allocatable :: x(:), w(:), r2(:), vp(:), vs(:), wint(:)
        real(dp) :: dt, tau, e
        integer :: i, j, jl, n, mo

        allocate(x(pn%n), w(pn%n), r2(pn%n), vp(pn%n), vs(pn%n), wint(pn%n))
        n = 0
        do i = 2, pn%n
            if (ieee_is_nan(pn%y(i, 1)) .or. ieee_is_nan(pn%y(i - 1, 1))) cycle
            if (abs(pn%tdel(i, 1) - pn%tdel(i - 1, 1)) > 1.0e-6_dp) cycle
            jl = 0
            do j = pn%m, 2, -1
                if (.not. ieee_is_nan(pn%y(i - 1, j))) then
                    jl = j
                    exit
                end if
            end do
            if (jl == 0) cycle
            dt = pn%t(i) - pn%t(i - 1)
            if (dt <= 0) cycle
            n = n + 1
            x(n) = pn%y(i - 1, 1) - pn%y(i - 1, jl)
            w(n) = log(state(1, i - 1)/state(2, i - 1))
            r2(n) = (pn%y(i, 1) - pn%y(i - 1, 1))**2/dt
            tau = pn%tau(i - 1, 1)
            ! diffusion only: the measurement error is left out of both models
            vp(n) = pil_futures_vol(pil%p, state(1, i - 1), state(2, i - 1), tau)**2
            e = exp(-ss%p%k*tau)
            vs(n) = e*e*ss%p%sx**2 + 2*ss%p%rho*e*ss%p%sx*ss%p%sp + ss%p%sp**2
            mo = min(12, max(1, int(modulo(pn%tdel(i, 1), 1.0_dp)*12) + 1))
            wint(n) = merge(1.0_dp, 0.0_dp, mo >= 11 .or. mo <= 3)
        end do
        call table(x(1:n), 'the slope ln(F_first/F_last)', r2, vp, vs, wint)
        call table(w(1:n), 'Pilipovic''s filtered ln(S/L)', r2, vp, vs, wint)
    end subroutine slope_vol

    subroutine table(key, what, r2, vp, vs, wint)
            real(dp), intent(in) :: key(:), r2(:), vp(:), vs(:), wint(:)
            character(len=*), intent(in) :: what
            real(dp) :: cut(0:5), a, b, c3, d
            real(dp), allocatable :: srt(:)
            integer :: q, c, k

            srt = key
            call sort(srt)
            cut(0) = -huge(1.0_dp)
            cut(5) = huge(1.0_dp)
            do q = 1, 4
                cut(q) = srt(max(1, nint(q*size(key)/5.0_dp)))
            end do
            write(output_unit, '(/,3a)') 'volatility of the first contract (annualized) by quintile of ', what, &
                ' the day before'
            write(output_unit, '(a)') '   quintile      from        to   days  Nov-Mar   realized  Pilipovic  ' &
                //'Schwartz-Smith'
            do q = 1, 5
                c = 0
                a = 0
                b = 0
                c3 = 0
                d = 0
                do k = 1, size(key)
                    if (key(k) <= cut(q - 1) .or. key(k) > cut(q)) cycle
                    c = c + 1
                    a = a + r2(k)
                    b = b + vp(k)
                    c3 = c3 + vs(k)
                    d = d + wint(k)
                end do
                if (c == 0) cycle
                write(output_unit, '(i8,2f10.3,i7,f9.2,3f11.3)') q, minval(key, mask=key > cut(q - 1)), &
                    maxval(key, mask=key <= cut(q)), c, d/c, sqrt(a/c), sqrt(b/c), sqrt(c3/c)
            end do
    end subroutine table

    subroutine sort(v)
        real(dp), intent(inout) :: v(:)
        real(dp) :: t
        integer :: i, j
        ! Shell sort
        integer :: gap
        gap = size(v)/2
        do while (gap > 0)
            do i = gap + 1, size(v)
                t = v(i)
                j = i
                do while (j > gap)
                    if (v(j - gap) <= t) exit
                    v(j) = v(j - gap)
                    j = j - gap
                end do
                v(j) = t
            end do
            gap = gap/2
        end do
    end subroutine sort

    subroutine smiles()
        integer :: i, ihi
        real(dp) :: ratio, best

        best = -huge(1.0_dp)
        ihi = pn%n
        do i = 1, pn%n
            ratio = state(1, i)/state(2, i)
            if (ratio > best) then
                best = ratio
                ihi = i
            end if
        end do
        write(output_unit, '(/,a)') 'Pilipovic Black implied volatilities of options on the third contract, ' &
            //'expiring at its last trade (Monte Carlo)'
        call smile(pn%n)
        if (ihi /= pn%n) call smile(ihi)
    end subroutine smiles

    subroutine smile(i)
        integer, intent(in) :: i
        real(dp), parameter :: mult(7) = [0.7_dp, 0.8_dp, 0.9_dp, 1.0_dp, 1.1_dp, 1.25_dp, 1.4_dp]
        real(dp) :: k(7), c(7), p(7), f0, t, se(7)
        type(iv_result) :: iv(7)
        integer :: j, jc, ns

        jc = min(3, pn%m)
        if (ieee_is_nan(pn%y(i, jc))) return
        t = pn%tau(i, jc)
        if (t <= 0) return
        f0 = pil_futures(pil%p, state(1, i), state(2, i), t, pn%tdel(i, jc))
        k = mult*f0
        ns = max(10, nint(t*252))
        call pil_mc_options(pil%p, state(1, i), state(2, i), t, 0.0_dp, pn%tdel(i, jc), k, ns, npaths, c, p, f0, se)
        do j = 1, 7
            if (mult(j) < 1) then
                iv(j) = bsm_implied_vol(qf_put, f0, k(j), t, 0.0_dp, 0.0_dp, p(j))
            else
                iv(j) = bsm_implied_vol(qf_call, f0, k(j), t, 0.0_dp, 0.0_dp, c(j))
            end if
        end do
        write(output_unit, '(3x,a,a,f8.3,a,f8.3,a,f6.3,a,f7.3,a)') pn%date(i), ': S', state(1, i), ', L', &
            state(2, i), ', S/L', state(1, i)/state(2, i), ', expiry', t, ' years'
        write(output_unit, '(a,7f8.2)') '      K/F ', mult
        write(output_unit, '(a,7f8.3)') '      vol ', iv%vol
    end subroutine smile
end program commodity_pilipovic
