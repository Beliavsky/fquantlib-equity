! Checks of qf_vx_garch: the maturity factor, the filter against a recursion
! written out by hand on a small panel (state inheritance and burn-in
! included), and recovery of the parameters, the level elasticity gamma
! included, from a simulated panel whose same-day shocks are correlated (multivariate Student t), where the
! date-clustered standard errors must exceed the inverse-Hessian ones.
program test_vx_garch
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp
    use qf_mc_random, only: counter_normal
    use qf_vx_garch
    implicit none
    logical :: all_ok

    all_ok = .true.
    call maturity_factor()
    call filter_by_hand()
    call recovery(vxg_gjr)
    call recovery(vxg_nagarch)
    if (.not. all_ok) error stop 'some VX GARCH checks failed'
    write(*, '(a)') 'all VX GARCH checks passed'
contains
    subroutine check(ok, name, value)
        logical, intent(in) :: ok
        character(*), intent(in) :: name
        real(dp), intent(in) :: value

        write(*, '(a,1x,a,1x,es10.3)') merge('pass', 'FAIL', ok), name, value
        all_ok = all_ok .and. ok
    end subroutine check

    subroutine maturity_factor()
        type(vx_garch_params) :: p
        real(dp) :: e, t

        p%k1 = 0.9_dp
        p%k2 = 10
        p%b = 1.3_dp
        p%rho = 1
        call check(abs(vx_garch_g(p, 30.0_dp) - 1) < 1.0e-15_dp, 'g(30 days) = 1', abs(vx_garch_g(p, 30.0_dp) - 1))
        t = 100.0_dp/365
        e = abs(vx_garch_g(p, 100.0_dp) - (exp(-p%k1*t) + p%b*exp(-p%k2*t))/(exp(-p%k1*30/365.0_dp) + &
            p%b*exp(-p%k2*30/365.0_dp)))
        call check(e < 1.0e-14_dp, 'rho = 1: g is a normalized sum of two exponentials', e)
        p%b = 0
        e = abs(vx_garch_g(p, 100.0_dp) - exp(-p%k1*70/365.0_dp))
        call check(e < 1.0e-14_dp, 'b = 0: g = exp(-k1 (tau - 30)/365)', e)
    end subroutine maturity_factor

    ! three contracts over four dates; contract 3 starts on date 3 and
    ! inherits contract 2's state; the 300-day returns are burn-in only
    subroutine filter_by_hand()
        integer, parameter :: n = 9
        integer :: date(n), expiry(n)
        real(dp) :: tau(n), ret(n), h(n), z(n), ll(n), he(n), lle(n), st(3), hbar, g, u, e, sx(n)
        type(vx_garch_params) :: p
        type(vx_garch_data) :: d
        integer :: i, c(n), order(n), kind

        ! given out of order on purpose
        date = [2, 1, 1, 3, 2, 3, 4, 4, 4]
        expiry = [20, 20, 50, 50, 50, 20, 20, 50, 400]
        tau = [18, 19, 49, 47, 48, 17, 16, 46, 300]
        ret = [0.03_dp, -0.02_dp, 0.01_dp, -0.04_dp, 0.05_dp, 0.02_dp, -0.01_dp, 0.015_dp, 0.007_dp]
        ! add contract 3 on date 3 as well
        date(9) = 3
        tau(9) = 301
        p%mu = -0.001_dp
        p%omega = 2.0e-4_dp
        p%a_neg = 0.05_dp
        p%a_pos = 0.25_dp
        p%beta = 0.7_dp
        p%nu = 5
        p%k1 = 0.9_dp
        p%k2 = 10
        p%b = 1.3_dp
        p%rho = 1
        p%alpha = 0.12_dp
        p%theta = -0.8_dp
        ! an external shock on each return's day (GARCH-X)
        sx = [0.5_dp, -1.2_dp, 0.3_dp, 2.0_dp, -0.4_dp, -0.7_dp, 1.1_dp, 0.0_dp, -2.5_dp]
        p%d_neg = 0.04_dp
        p%d_pos = -0.01_dp
        call vx_garch_set_data(date, expiry, tau, ret, 5.0_dp, 250.0_dp, d, s=sx)
        do kind = vxg_gjr, vxg_nagarch
        p%kind = kind
        call vx_garch_filter(p, d, h, z, ll)
        ! the same by hand, sorted by (date, expiry): positions in the input
        order = [2, 3, 1, 5, 6, 4, 9, 7, 8]
        c = [1, 2, 1, 2, 1, 2, 3, 1, 2]
        if (kind == vxg_gjr) then
            hbar = p%omega/(1 - p%beta - 0.5_dp*(p%a_neg + p%a_pos) - 0.5_dp*(p%d_neg + p%d_pos))
        else
            hbar = p%omega/(1 - p%beta - p%alpha*(1 + p%theta**2) - 0.5_dp*(p%d_neg + p%d_pos))
        end if
        st = -1
        do i = 1, n
            if (st(c(i)) < 0) then
                if (i > 1 .and. date(order(max(i - 1, 1))) == date(order(i))) then
                    st(c(i)) = he(i - 1)
                else
                    st(c(i)) = hbar
                end if
            end if
            he(i) = st(c(i))
            g = vx_garch_g(p, tau(order(i)))
            u = (ret(order(i)) - p%mu)/g
            lle(i) = 0
            if (tau(order(i)) <= 250) lle(i) = vx_garch_logpdf(ret(order(i)) - p%mu, g*g*he(i), p%nu)
            if (kind == vxg_gjr) then
                st(c(i)) = p%omega + merge(p%a_neg, p%a_pos, u < 0)*u*u + p%beta*he(i)
            else
                st(c(i)) = p%omega + p%alpha*(u - p%theta*sqrt(he(i)))**2 + p%beta*he(i)
            end if
            st(c(i)) = st(c(i)) + merge(p%d_neg, p%d_pos, sx(order(i)) < 0)*sx(order(i))**2*he(i)
        end do
        e = maxval(abs(h - he)/he) + maxval(abs(ll - lle))
        call check(e < 1.0e-14_dp, merge('GJR    ', 'NAGARCH', kind == vxg_gjr)// &
            ' filter = recursion by hand (sorting, inheritance, burn-in, external shock)', e)
        end do
        call check(d%ncontract == 3 .and. d%ndate == 4 .and. count(d%used) == 8, 'panel bookkeeping', 0.0_dp)
        e = abs(vx_garch_logpdf(0.3_dp, 2.0_dp, 0.0_dp) - (-0.5_dp*(log(2*acos(-1.0_dp)) + log(2.0_dp) + 0.045_dp)))
        ! standardized t with nu = 4: Gamma(5/2)/(Gamma(2) sqrt(pi)) = 3/4, scale sqrt((nu - 2) v)
        e = e + abs(vx_garch_logpdf(0.3_dp, 2.0_dp, 4.0_dp) - (log(0.75_dp) - 0.5_dp*log(2.0_dp*2.0_dp) - &
            2.5_dp*log(1 + 0.09_dp/(2*2.0_dp))))
        call check(e < 1.0e-14_dp, 'normal and standardized t log densities', e)
    end subroutine filter_by_hand

    ! 2400 trading days; a contract expires every 21 days and lists 240 days
    ! before; tau in calendar days = trading days x 365/252
    subroutine recovery(kind)
        integer, intent(in) :: kind
        integer, parameter :: ndays = 2400, life = 240, step = 21, nu = 6
        real(dp), parameter :: rc = 0.7_dp
        type(vx_garch_params) :: p, s
        type(vx_garch_result) :: r
        integer, allocatable :: date(:), expiry(:)
        real(dp), allocatable :: tau(:), ret(:), price(:)
        real(dp) :: st(ndays/step + life/step + 2), fp(ndays/step + life/step + 2), hbar, prev, f, w, zz, g, u, hh, e, worst
        logical :: started(size(st)), free(vxg_np)
        integer :: t, j, n, k, jmax
        integer(int64), parameter :: seed = 20261221
        integer(int64) :: cnt

        p%mu = -1.0e-3_dp
        p%omega = 1.4e-4_dp
        p%a_neg = 0.04_dp
        p%a_pos = 0.29_dp
        p%beta = 0.75_dp
        p%nu = nu
        p%k1 = 0.9_dp
        p%k2 = 10
        p%b = 1.3_dp
        p%rho = 1
        p%gamma = 0.5_dp
        if (kind == vxg_nagarch) then
            p%kind = vxg_nagarch
            p%a_neg = 0
            p%a_pos = 0
            p%alpha = 0.12_dp
            p%theta = -1
            p%beta = 0.70_dp
            p%omega = 1.65e-3_dp*(1 - vx_garch_persistence(p))
        else
            p%alpha = 0
            p%theta = 0
        end if
        hbar = p%omega/(1 - vx_garch_persistence(p))
        jmax = size(st)
        allocate(date(ndays*13), expiry(ndays*13), tau(ndays*13), ret(ndays*13), price(ndays*13))
        n = 0
        started = .false.
        cnt = 0
        do t = 1, ndays
            ! common factor and common chi-square for the day
            f = counter_normal(int(t, int64), 1_int64, seed)
            w = 0
            do k = 1, nu
                w = w + counter_normal(int(t, int64)*16 + k, 2_int64, seed)**2
            end do
            prev = hbar
            ! contract j expires on day j*step; trades on days (j*step - life, j*step)
            do j = 1, jmax
                if (.not. (t > j*step - life .and. t < j*step)) cycle
                if (.not. started(j)) then
                    st(j) = prev
                    fp(j) = 20
                    started(j) = .true.
                end if
                hh = st(j)
                prev = hh
                cnt = cnt + 1
                zz = (sqrt(rc)*f + sqrt(1 - rc)*counter_normal(cnt, 3_int64, seed))*sqrt((nu - 2)/w)
                n = n + 1
                date(n) = t
                expiry(n) = j*step
                tau(n) = (j*step - t)*365.0_dp/252
                price(n) = fp(j)
                g = vx_garch_g(p, tau(n))*(fp(j)/vxg_fref)**p%gamma
                ret(n) = p%mu + g*sqrt(hh)*zz
                fp(j) = fp(j)*exp(ret(n))
                u = (ret(n) - p%mu)/g
                if (kind == vxg_gjr) then
                    st(j) = p%omega + merge(p%a_neg, p%a_pos, u < 0)*u*u + p%beta*hh
                else
                    st(j) = p%omega + p%alpha*(u/sqrt(hh) - p%theta)**2*hh + p%beta*hh
                end if
            end do
        end do
        block
            type(vx_garch_data) :: d
            call vx_garch_set_data(date(:n), expiry(:n), tau(:n), ret(:n), 5.0_dp, 250.0_dp, d, price(:n))
            s = p
            s%gamma = 0
            s%a_neg = 0.1_dp
            s%a_pos = 0.1_dp
            s%beta = 0.8_dp
            if (kind == vxg_nagarch) then
                s%alpha = 0.08_dp
                s%theta = 0
            end if
            s%omega = hbar*(1 - vx_garch_persistence(s))
            s%nu = 8
            s%k1 = 0.5_dp
            s%k2 = 15
            s%b = 1
            free = .true.
            free(vxg_gx:) = .false.
            free(vxg_rho) = .false.
            call vx_garch_fit(d, s, free, r)
            write(*, '(a,a,i0,a,i0,a,l1)') merge('  GJR     ', '  NAGARCH ', kind == vxg_gjr), 'simulated panel: ', count(d%used), ' returns used, ', d%ndate, &
                ' dates; converged ', r%converged
        end block
        worst = 0
        write(*, '(a)') '  parameter, true, estimate, se_naive, se_cluster'
        do k = 1, vxg_np
            if (.not. r%free(k)) cycle
            e = abs(r%value(k) - value_of(p, k))/r%se_cluster(k)
            worst = max(worst, e)
            write(*, '(2x,a6,4es12.4)') vxg_names(k), value_of(p, k), r%value(k), r%se_naive(k), r%se_cluster(k)
        end do
        call check(worst < 4, 'parameters recovered within 4 clustered standard errors (worst, in SEs)', worst)
        ! mu, omega, beta, nu and the shock terms; the maturity factor is identified
        ! across contracts of one day, where the common shock cancels, and its
        ! clustered SEs are not larger
        block
            integer, parameter :: ks(7) = [vxg_mu, vxg_omega, vxg_aneg, vxg_apos, vxg_beta, vxg_nu, vxg_alpha]
            e = minval(r%se_cluster(ks)/r%se_naive(ks), mask=r%free(ks))
        end block
        call check(e > 1.3_dp, 'correlated same-day shocks: clustered SEs of mu, omega, a, beta, nu exceed '// &
            'naive ones (smallest ratio)', e)
    end subroutine recovery

    real(dp) function value_of(p, k) result(v)
        type(vx_garch_params), intent(in) :: p
        integer, intent(in) :: k
        real(dp) :: a(vxg_np)

        a = [p%mu, p%omega, p%a_neg, p%a_pos, p%beta, p%nu, p%k1, p%k2, p%b, p%rho, p%gamma, p%alpha, p%theta, p%gx, p%d_neg, p%d_pos]
        v = a(k)
    end function value_of
end program test_vx_garch
