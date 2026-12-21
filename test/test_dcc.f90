! Checks of qf_dcc: the bivariate t and normal densities against closed forms,
! the filter against the recursion written out by hand (asymmetric term and
! covariate target), and recovery of an asymmetric DCC with a covariate
! target from a simulated series.
program test_dcc
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp
    use qf_mc_random, only: counter_normal
    use qf_dcc
    implicit none
    logical :: all_ok

    all_ok = .true.
    call densities()
    call filter_by_hand()
    call recovery()
    if (.not. all_ok) error stop 'some DCC checks failed'
    write(*, '(a)') 'all DCC checks passed'
contains
    subroutine check(ok, name, value)
        logical, intent(in) :: ok
        character(*), intent(in) :: name
        real(dp), intent(in) :: value

        write(*, '(a,1x,a,1x,es10.3)') merge('pass', 'FAIL', ok), name, value
        all_ok = all_ok .and. ok
    end subroutine check

    subroutine densities()
        real(dp), parameter :: pi = acos(-1.0_dp)
        real(dp) :: e, q

        ! normal with rho = 0.5 at (1, -0.5): q = (1 + 0.5 + 0.25)/0.75
        q = 1.75_dp/0.75_dp
        e = abs(dcc_logpdf(1.0_dp, -0.5_dp, 0.5_dp, 0.0_dp) - (-log(2*pi*sqrt(0.75_dp)) - 0.5_dp*q))
        ! t with nu = 4: Gamma(3)/Gamma(2) = 2, scale pi (nu - 2) sqrt(1 - rho^2)
        e = e + abs(dcc_logpdf(1.0_dp, -0.5_dp, 0.5_dp, 4.0_dp) - (log(2.0_dp) - log(2*pi*sqrt(0.75_dp)) - &
            3*log(1 + q/2)))
        call check(e < 1.0e-14_dp, 'bivariate normal and standardized t densities', e)
    end subroutine densities

    subroutine filter_by_hand()
        integer, parameter :: n = 6
        real(dp) :: e(2, n), x(2, n), rho(n), ll(n), r2(n), q(3), nb(3), s, n1, n2, err
        type(dcc_params) :: p
        logical :: use(n), ok
        integer :: t

        e(1, :) = [0.5_dp, -1.2_dp, 0.3_dp, 2.0_dp, -0.4_dp, -1.5_dp]
        e(2, :) = [-0.2_dp, 1.5_dp, -0.6_dp, -1.0_dp, 0.9_dp, 1.1_dp]
        x(1, :) = [0.1_dp, -0.2_dp, 0.3_dp, 0.0_dp, 0.5_dp, -0.1_dp]
        x(2, :) = [-0.05_dp, 0.1_dp, 0.2_dp, -0.3_dp, 0.0_dp, 0.15_dp]
        use = [.true., .true., .false., .true., .true., .true.]
        p%a = 0.05_dp
        p%b = 0.85_dp
        p%g = 0.04_dp
        p%nu = 6
        p%c = [-0.8_dp, 0.5_dp, -0.3_dp]
        p%sgn = [1, -1]
        call dcc_filter(p, e, x, use, rho, ll, ok)
        nb = 0
        do t = 1, n
            if (.not. use(t)) cycle
            n1 = min(e(1, t), 0.0_dp)
            n2 = max(e(2, t), 0.0_dp)
            nb = nb + [n1*n1, n2*n2, n1*n2]
        end do
        nb = nb/count(use)
        err = 0
        do t = 1, n
            s = tanh(p%c(0) + p%c(1)*x(1, t) + p%c(2)*x(2, t))
            if (t == 1) then
                q = [1.0_dp, 1.0_dp, s]
            else
                n1 = min(e(1, t - 1), 0.0_dp)
                n2 = max(e(2, t - 1), 0.0_dp)
                q = (1 - p%a - p%b)*[1.0_dp, 1.0_dp, s] - p%g*nb + p%a*[e(1, t - 1)**2, e(2, t - 1)**2, &
                    e(1, t - 1)*e(2, t - 1)] + p%g*[n1*n1, n2*n2, n1*n2] + p%b*q
            end if
            r2(t) = q(3)/sqrt(q(1)*q(2))
            if (use(t)) err = max(err, abs(ll(t) - dcc_logpdf(e(1, t), e(2, t), r2(t), p%nu)))
        end do
        err = err + maxval(abs(rho - r2)) + abs(ll(3))
        call check(ok .and. err < 1.0e-14_dp, 'filter = recursion by hand (asymmetry, covariate target, mask)', err)
    end subroutine filter_by_hand

    subroutine recovery()
        integer, parameter :: n = 4000, nu = 7
        type(dcc_params) :: p, s
        type(dcc_result) :: r
        real(dp) :: e(2, n), x(2, n), q(3), nb(3), w, rr, z1, z2, n1, n2, st, worst, ev, tv(dcc_np)
        logical :: use(n), free(dcc_np)
        integer :: t, k, it
        integer(int64), parameter :: seed = 7

        p%a = 0.04_dp
        p%b = 0.90_dp
        ! (1 - a - b) S_t - g Nbar must stay positive definite: keep the
        ! target away from -1
        p%g = 0.03_dp
        p%nu = nu
        p%c = [-0.7_dp, 0.5_dp, 0.0_dp]
        p%sgn = [1, -1]
        do t = 1, n
            ! a persistent covariate
            if (t == 1) then
                x(1, t) = 0
            else
                x(1, t) = 0.97_dp*x(1, t - 1) + 0.1_dp*counter_normal(int(t, int64), 9_int64, seed)
            end if
        end do
        x(2, :) = 0
        ! Nbar of the true process is not known in advance: iterate the
        ! simulation twice, the second time with the first pass's Nbar
        nb = [0.3_dp, 0.3_dp, -0.15_dp]
        do it = 1, 3
            do t = 1, n
                st = tanh(p%c(0) + p%c(1)*x(1, t))
                if (t == 1) then
                    q = [1.0_dp, 1.0_dp, st]
                else
                    n1 = min(e(1, t - 1), 0.0_dp)
                    n2 = max(e(2, t - 1), 0.0_dp)
                    q = (1 - p%a - p%b)*[1.0_dp, 1.0_dp, st] - p%g*nb + p%a*[e(1, t - 1)**2, e(2, t - 1)**2, &
                        e(1, t - 1)*e(2, t - 1)] + p%g*[n1*n1, n2*n2, n1*n2] + p%b*q
                end if
                rr = q(3)/sqrt(q(1)*q(2))
                w = 0
                do k = 1, nu
                    w = w + counter_normal(int(t, int64)*16 + k, 3_int64, seed)**2
                end do
                z1 = counter_normal(int(t, int64), 1_int64, seed)
                z2 = rr*z1 + sqrt(1 - rr*rr)*counter_normal(int(t, int64), 2_int64, seed)
                e(:, t) = [z1, z2]*sqrt((nu - 2)/w)
            end do
            nb = 0
            do t = 1, n
                n1 = min(e(1, t), 0.0_dp)
                n2 = max(e(2, t), 0.0_dp)
                nb = nb + [n1*n1, n2*n2, n1*n2]
            end do
            nb = nb/n
        end do
        use = .true.
        s = p
        s%a = 0.02_dp
        s%b = 0.8_dp
        s%g = 0.02_dp
        s%nu = 10
        s%c = [-0.5_dp, 0.0_dp, 0.0_dp]
        free = .true.
        free(dcc_c2) = .false.
        call dcc_fit(e, x, use, s, free, r)
        write(*, '(a,l1,a,f0.1)') '  simulated: converged ', r%converged, ', loglik ', r%loglik
        write(*, '(a)') '  parameter, true, estimate, se_naive, se_robust'
        worst = 0
        do k = 1, dcc_np
            if (.not. r%free(k)) cycle
            tv = [p%a, p%b, p%g, p%nu, p%c(0), p%c(1), p%c(2)]
            ev = tv(k)
            write(*, '(2x,a3,4es12.4)') dcc_names(k), ev, r%value(k), r%se_naive(k), r%se(k)
            worst = max(worst, abs(r%value(k) - ev)/r%se(k))
        end do
        call check(worst < 4, 'asymmetric DCC with covariate target recovered within 4 robust SEs (worst)', worst)
    end subroutine recovery
end program test_dcc
