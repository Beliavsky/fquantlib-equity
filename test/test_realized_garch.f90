! Realized GARCH: the filter against a hand recursion, and recovery of the
! parameters from a simulated sample.
program test_realized_garch
    use qf_equity, only: dp
    use qf_realized_garch
    implicit none
    integer :: fails = 0

    call hand()
    call recovery()
    if (fails > 0) then
        print '(i0,a)', fails, ' Realized GARCH check(s) failed'
        error stop 1
    end if
    print '(a)', 'all Realized GARCH checks passed'
contains
    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what

        if (.not. ok) then
            fails = fails + 1
            print '(2a)', 'FAIL: ', what
        end if
    end subroutine check

    subroutine hand()
        type(rg_params) :: p
        real(dp) :: r(3), x(3), logh(4), z(3), u(3), lr(3), lx(3), lh, sh, zz, uu, ll
        integer :: t

        p = rg_params(0.05_dp, -0.4_dp, 0.96_dp, -0.12_dp, 0.06_dp, 0.25_dp, -0.3_dp, 0.95_dp, -0.04_dp, &
            0.09_dp, 0.45_dp)
        r = [-0.012_dp, 0.004_dp, 0.021_dp]
        x = [1.5e-4_dp, 0.6e-4_dp, 2.2e-4_dp]
        call rg_filter(p, r, x, logh, z, u, lr, lx)
        lh = -0.4_dp/0.04_dp
        ll = 0
        do t = 1, 3
            call check(abs(logh(t) - lh) < 1e-12_dp, 'log h recursion')
            sh = exp(lh/2)
            zz = (r(t) - 0.05_dp*sh + sh*sh/2)/sh
            uu = (log(x(t)) + 0.3_dp - 0.95_dp*lh + 0.04_dp*zz - 0.09_dp*(zz*zz - 1))/0.45_dp
            call check(abs(z(t) - zz) < 1e-12_dp .and. abs(u(t) - uu) < 1e-12_dp, 'shocks')
            ll = ll - 0.5_dp*(log(8*atan(1.0_dp)) + lh + zz*zz) - 0.5_dp*(log(8*atan(1.0_dp)) + &
                2*log(0.45_dp) + uu*uu)
            lh = -0.4_dp + 0.96_dp*lh - 0.12_dp*zz + 0.06_dp*(zz*zz - 1) + 0.25_dp*0.45_dp*uu
        end do
        call check(abs(logh(4) - lh) < 1e-12_dp, 'forecast')
        call check(abs(sum(lr + lx) - ll) < 1e-10_dp, 'log-likelihood')
    end subroutine hand

    subroutine recovery()
        integer, parameter :: n = 5000
        type(rg_params) :: p, start
        type(rg_result) :: res
        real(dp) :: r(n), x(n), lh, sh, z, u, tv(rg_np), worst
        integer :: t, k, seed(64)
        logical :: free(rg_np)

        p = rg_params(0.04_dp, 0.03_dp*log(1.0e-4_dp), 0.97_dp, -0.15_dp, 0.04_dp, 0.3_dp, -0.4_dp, 1.0_dp, &
            -0.05_dp, 0.08_dp, 0.4_dp)
        seed = 12345
        call random_seed(put=seed(:size_seed()))
        lh = p%omega/(1 - p%beta)
        do t = 1, n
            z = gauss()
            u = gauss()
            sh = exp(lh/2)
            r(t) = p%lambda*sh - sh*sh/2 + sh*z
            x(t) = exp(p%xi + p%phi*lh + p%delta1*z + p%delta2*(z*z - 1) + p%sigma*u)
            lh = p%omega + p%beta*lh + p%tau1*z + p%tau2*(z*z - 1) + p%gamma*p%sigma*u
        end do
        start = rg_params()
        start%omega = (1 - start%beta)*log(sum(r**2)/n)
        start%xi = sum(log(x))/n - log(sum(r**2)/n)
        free = .true.
        call rg_fit(r, x, start, free, res, several=.true.)
        call check(res%converged, 'recovery converged')
        tv = rg_vector(p)
        worst = 0
        print '(a)', 'recovery: parameter, true, estimate, robust se'
        do k = 1, rg_np
            print '(a8,3f10.4)', rg_names(k), tv(k), res%value(k), res%se(k)
            if (res%se(k) > 0) worst = max(worst, abs(res%value(k) - tv(k))/res%se(k))
            call check(res%se(k) > 0, 'standard error '//trim(rg_names(k)))
        end do
        print '(a,f0.2)', 'worst |estimate - true|/se: ', worst
        call check(worst < 3.5_dp, 'recovery within 3.5 standard errors')
    end subroutine recovery

    integer function size_seed() result(m)
        call random_seed(size=m)
    end function size_seed

    real(dp) function gauss() result(g)
        real(dp) :: a, b

        call random_number(a)
        call random_number(b)
        g = sqrt(-2*log(1 - a))*cos(8*atan(1.0_dp)*b)
    end function gauss
end program test_realized_garch
