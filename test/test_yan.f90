! Tests of qf_yan: Yan's (2002) Tables 1 and 2 (European futures calls under
! his five models), the Heston limit, a Black limit with Gaussian factors
! and deterministic rates, Monte Carlo with every factor and jumps, his
! printed closed form for vartheta_0 against the quadrature, and the
! futures loading beta_r against its ODE.
program test_yan
    use qf_equity, only: dp, qf_call, qf_put
    use qf_yan
    use qf_heston, only: heston_parameters, heston_result, heston_price
    implicit none
    logical :: pass

    pass = .true.
    call check_tables()
    call check_closed_form()
    call check_beta_r()
    call check_heston()
    call check_black()
    call check_monte_carlo()
    if (.not. pass) then
        print '(a)', 'test_yan: FAILED'
        error stop 1
    end if
    print '(a)', 'test_yan: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    ! Yan's Models 1-5. His footnote 5 moves the jump variance into V
    ! (V = 0.0425, theta_V = 0.085), but his Model 2 prices are reproduced
    ! by moving it into sigma_S^2 and keeping V = 0.04 and theta_V = 0.08
    ! (the variance jumps simply dropped). Models 3-5 then fix V at 0.04, r
    ! at 0.06 and delta at 0.03 in turn.
    subroutine model(m, p, x)
        integer, intent(in) :: m
        type(yan_params), intent(out) :: p
        type(yan_state), intent(out) :: x
        real(dp) :: jv
        p = yan_params()
        x = yan_state()
        jv = p%lambda*(p%mu_j**2 + (exp(p%sigma_j**2) - 1)*(1 + p%mu_j)**2)
        if (m >= 2) then
            p%lambda = 0
            p%sigma_s = sqrt(p%sigma_s**2 + jv)
        end if
        if (m >= 3) p%sigma_v = 0            ! V stays at 0.04 = theta_V/kappa_V
        if (m >= 4) p%sigma_r = 0            ! r stays at 0.06 = theta_r/kappa_r
        if (m >= 5) p%sigma_d = 0            ! delta stays at 0.03 = theta_d/kappa_d
    end subroutine model

    ! ln H as printed (eq. 13 with xi_r = sqrt(kappa_r^2 + 2 sigma_r^2)) less
    ! ln H as solved: the printed r part of beta0 is minus the CIR bond
    ! exponent, -theta_r int beta_r instead of +theta_r int beta_r
    real(dp) function printed_shift(p, x, s) result(dl)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        real(dp), intent(in) :: s
        real(dp) :: b0, br, bd, xi, e, bpr, b0r, c, kd, sd, ed
        call yan_loadings(p, s, b0, br, bd)
        kd = p%kappa_d
        sd = p%sigma_d
        ed = exp(-kd*s)
        c = p%sigma_s*sd*p%rho1 + p%theta_d
        ! the delta part of beta0, the same printed and solved
        b0 = b0 - (sd**2*s/(2*kd**2) - c*s/kd - c*ed/kd**2 + (4*sd**2*ed - sd**2*ed**2)/(4*kd**3) + c/kd**2 &
            - 3*sd**2/(4*kd**3))
        if (p%sigma_r > 0) then
            xi = sqrt(p%kappa_r**2 + 2*p%sigma_r**2)
            e = 1 - exp(-xi*s)
            bpr = 2*e/(2*xi - (xi - p%kappa_r)*e)
            b0r = -p%theta_r/p%sigma_r**2*(2*log(1 - (xi - p%kappa_r)*e/(2*xi)) + (xi - p%kappa_r)*s)
        else
            bpr = br
            b0r = -p%theta_r/p%kappa_r*(s - (1 - exp(-p%kappa_r*s))/p%kappa_r)
        end if
        dl = b0r - b0 + (bpr - br)*x%r
    end function printed_shift

    subroutine check_tables()
        real(dp), parameter :: tab(7, 5, 6) = reshape([ &
            30.35_dp, 20.50_dp, 11.20_dp, 4.29_dp, 1.07_dp, 0.18_dp, 0.02_dp, &
            30.34_dp, 20.49_dp, 11.16_dp, 4.25_dp, 1.03_dp, 0.16_dp, 0.02_dp, &
            30.33_dp, 20.48_dp, 11.15_dp, 4.24_dp, 1.02_dp, 0.15_dp, 0.01_dp, &
            30.33_dp, 20.48_dp, 11.15_dp, 4.24_dp, 1.02_dp, 0.15_dp, 0.01_dp, &
            30.37_dp, 20.53_dp, 11.57_dp, 4.42_dp, 1.15_dp, 0.19_dp, 0.01_dp, &
            30.80_dp, 20.94_dp, 11.55_dp, 4.45_dp, 1.10_dp, 0.18_dp, 0.02_dp, &
            30.78_dp, 20.92_dp, 11.50_dp, 4.38_dp, 1.04_dp, 0.15_dp, 0.02_dp, &
            30.77_dp, 20.91_dp, 11.49_dp, 4.37_dp, 1.03_dp, 0.14_dp, 0.01_dp, &
            30.77_dp, 20.91_dp, 11.49_dp, 4.37_dp, 1.03_dp, 0.14_dp, 0.01_dp, &
            30.88_dp, 21.04_dp, 11.72_dp, 4.71_dp, 1.56_dp, 0.22_dp, 0.02_dp, &
            30.64_dp, 21.59_dp, 13.03_dp, 6.87_dp, 3.11_dp, 1.54_dp, 0.44_dp, &
            30.60_dp, 21.51_dp, 12.89_dp, 6.69_dp, 2.96_dp, 1.13_dp, 0.38_dp, &
            30.56_dp, 21.16_dp, 12.85_dp, 6.65_dp, 2.91_dp, 1.07_dp, 0.31_dp, &
            30.55_dp, 21.16_dp, 12.84_dp, 6.65_dp, 2.90_dp, 1.07_dp, 0.31_dp, &
            30.72_dp, 21.40_dp, 13.22_dp, 7.10_dp, 3.30_dp, 1.32_dp, 0.45_dp, &
            31.08_dp, 21.69_dp, 13.35_dp, 7.06_dp, 3.21_dp, 1.57_dp, 0.45_dp, &
            31.03_dp, 21.60_dp, 13.18_dp, 6.84_dp, 3.01_dp, 1.14_dp, 0.38_dp, &
            30.98_dp, 21.54_dp, 13.13_dp, 6.80_dp, 2.96_dp, 1.08_dp, 0.31_dp, &
            31.02_dp, 21.54_dp, 13.12_dp, 6.79_dp, 2.95_dp, 1.07_dp, 0.31_dp, &
            31.52_dp, 21.88_dp, 13.63_dp, 7.39_dp, 3.47_dp, 1.41_dp, 0.49_dp, &
            31.33_dp, 22.84_dp, 15.58_dp, 9.95_dp, 5.98_dp, 3.42_dp, 1.87_dp, &
            31.18_dp, 22.60_dp, 15.24_dp, 9.54_dp, 5.58_dp, 3.08_dp, 1.62_dp, &
            31.04_dp, 22.45_dp, 15.09_dp, 9.40_dp, 5.43_dp, 2.91_dp, 1.43_dp, &
            31.02_dp, 22.44_dp, 15.07_dp, 9.38_dp, 5.42_dp, 2.90_dp, 1.43_dp, &
            31.45_dp, 23.00_dp, 15.78_dp, 10.15_dp, 6.13_dp, 3.49_dp, 1.87_dp, &
            31.78_dp, 23.27_dp, 15.95_dp, 10.24_dp, 6.20_dp, 3.56_dp, 1.97_dp, &
            31.61_dp, 22.99_dp, 15.56_dp, 9.79_dp, 5.75_dp, 3.19_dp, 1.68_dp, &
            31.46_dp, 22.84_dp, 15.41_dp, 9.64_dp, 5.60_dp, 3.01_dp, 1.49_dp, &
            31.45_dp, 22.82_dp, 15.39_dp, 9.62_dp, 5.57_dp, 3.00_dp, 1.49_dp, &
            31.92_dp, 23.44_dp, 16.16_dp, 10.45_dp, 6.35_dp, 3.64_dp, 1.96_dp], [7, 5, 6])
        real(dp), parameter :: taus(6) = [0.2_dp, 0.2_dp, 0.5_dp, 0.5_dp, 1.0_dp, 1.0_dp], &
            tauf(6) = [0.25_dp, 0.45_dp, 0.55_dp, 0.75_dp, 1.05_dp, 1.25_dp]
        ! entries with a 5 printed for a 2 (21.29, 1.24, 1.27 and 21.21 by every check)
        integer, parameter :: ntypo = 4, typo(3, ntypo) = reshape([2, 1, 3, 6, 1, 3, 6, 1, 4, 2, 2, 3], [3, ntypo])
        type(yan_params) :: p
        type(yan_state) :: x, xp
        real(dp) :: c(7, 5), cp(7, 5), err(5), rms5, k
        integer :: ib, m, j, n5
        logical :: skip

        err = 0
        rms5 = 0
        n5 = 0
        print '(a)', 'Yan Tables 1-2: call prices as solved, as printed (his beta0), paper'
        do ib = 1, 6
            print '(a,f4.1,a,f5.2)', 'option expiry ', taus(ib), ', futures maturity ', tauf(ib)
            do m = 1, 5
                call model(m, p, x)
                xp = x
                xp%s = x%s*exp(printed_shift(p, x, tauf(ib) - taus(ib)))
                do j = 1, 7
                    k = 60 + 10.0_dp*j
                    c(j, m) = yan_option(p, x, qf_call, k, taus(ib), tauf(ib))
                    cp(j, m) = yan_option(p, xp, qf_call, k, taus(ib), tauf(ib))
                    skip = any(typo(1, :) == j .and. typo(2, :) == m .and. typo(3, :) == ib)
                    if (m == 5) then
                        rms5 = rms5 + (cp(j, m) - tab(j, m, ib))**2
                        n5 = n5 + 1
                    else if (.not. skip) then
                        err(m) = max(err(m), abs(cp(j, m) - tab(j, m, ib)))
                    end if
                end do
            end do
            do j = 1, 7
                print '(f6.0,5(2f8.3,f7.2,2x))', 60 + 10.0_dp*j, (c(j, m), cp(j, m), tab(j, m, ib), m = 1, 5)
            end do
        end do
        print '(a,4f7.4,a,f7.4)', 'max error as printed, Models 1-4 (4 misprints excluded):', err(1:4), &
            '; Model 5 rms', sqrt(rms5/n5)
        call expect(err(1) < 0.006_dp, 'Model 1 as printed')
        call expect(err(2) < 0.0065_dp, 'Model 2 as printed')
    end subroutine check_tables

    ! Yan's closed form for f (eq. 28 and Appendix 2) with beta_r and beta0
    ! as solved, against the quadrature in yan_cf. Two fixes to the transcription
    ! in comm_equations.tex: -sigma_d^2 phi^2 beta_d^2/2 (not sigma_r, beta_r) in
    ! the tau coefficient, and the factor (xi_V + kappa_V - sigma_V rho2 i phi)
    ! on the first log term of the jump integral. Needs kappa_d = 1 (the
    ! printed (1 + beta_d) stands for (1 + kappa_d beta_d)), sigma_r, sigma_V > 0
    ! and phi away from 0 and -i.
    complex(dp) function paper_cf(p, x, phi, tau, s) result(f)
        type(yan_params), intent(in) :: p
        type(yan_state), intent(in) :: x
        complex(dp), intent(in) :: phi
        real(dp), intent(in) :: tau, s
        complex(dp), parameter :: ci = (0.0_dp, 1.0_dp)
        complex(dp) :: iph, xr, xv, brr, bv, q, d1, d2, lg, m, t0, tr, td, tv, cr
        real(dp) :: b0, bbr, bbd, sd, ss, r1, kd

        call yan_loadings(p, s, b0, bbr, bbd)
        iph = ci*phi
        sd = p%sigma_d
        ss = p%sigma_s
        r1 = p%rho1
        kd = p%kappa_d
        brr = p%sigma_r**2*iph*bbr - p%kappa_r
        cr = iph - 1 + 0.5_dp*p%sigma_r**2*iph*iph*bbr**2 - p%kappa_r*iph*bbr
        xr = sqrt(brr**2 - 2*p%sigma_r**2*cr)
        tr = 2*cr*(1 - exp(-xr*tau))/(2*xr - (xr + brr)*(1 - exp(-xr*tau)))
        td = (iph + iph*bbd*kd)*(exp(-kd*tau) - 1)/kd
        bv = p%sigma_v*p%rho2*iph - p%kappa_v
        xv = sqrt(bv**2 - iph*(iph - 1)*p%sigma_v**2)
        tv = iph*(iph - 1)*(1 - exp(-xv*tau))/(2*xv - (xv + bv)*(1 - exp(-xv*tau)))
        q = iph*(iph - 1)
        m = exp(iph*(log(1 + p%mu_j) - 0.5_dp*p%sigma_j**2) + 0.5_dp*iph*iph*p%sigma_j**2)
        d1 = xv - bv - p%theta_j*q
        d2 = xv + bv + p%theta_j*q
        lg = log(2*xv - d2*(1 - exp(-xv*tau)))
        t0 = -p%theta_v/p%sigma_v**2*2*log(1 - (xv + bv)*(1 - exp(-xv*tau))/(2*xv)) &
            - p%theta_r/p%sigma_r**2*2*log(1 - (xr + brr)*(1 - exp(-xr*tau))/(2*xr)) &
            - p%theta_v/p%sigma_v**2*(xv + bv)*tau - p%theta_r/p%sigma_r**2*(xr + brr)*tau &
            - (p%lambda - 0.5_dp*ss**2*iph*iph - 0.5_dp*sd**2*iph*iph*bbd**2 - iph*iph*bbd*ss*sd*r1 &
            + p%lambda*p%mu_j*iph + 0.5_dp*ss**2*iph - p%theta_r*iph*bbr - p%theta_d*iph*bbd)*tau &
            + (sd**2*iph*iph*(1 + bbd)**2/(2*kd**2) - (iph + iph*bbd)*(sd**2*iph*bbd + ss*sd*r1*iph + p%theta_d)/kd)*tau &
            + (-iph - iph*bbd)*(sd**2*iph*bbd + ss*sd*r1*iph + p%theta_d)/kd**2*exp(-kd*tau) &
            + sd**2*(iph + iph*bbd)**2/(-4*kd**3)*exp(-2*kd*tau) + sd**2*(iph + iph*bbd)**2/kd**3*exp(-kd*tau) &
            + (3*sd**2*(iph + iph*bbd)**2 - 4*kd*(iph + iph*bbd)*(sd**2*iph*bbd + ss*sd*r1*iph + p%theta_d)) &
            /(-4*kd**3) &
            + p%lambda*m*(xv - bv)*(tau/d1 - lg/(-xv*d1)) + p%lambda*m*(xv + bv)/(-xv*d2)*lg &
            + log(2*xv)*p%lambda*m*((xv - bv)/(-xv*d1) - (xv + bv)/(-xv*d2))
        f = exp(iph*log(x%s) + t0 + tr*x%r + td*x%delta + tv*x%v + iph*(b0 + bbr*x%r + bbd*x%delta))
    end function paper_cf

    subroutine check_closed_form()
        type(yan_params) :: p
        type(yan_state) :: x
        complex(dp) :: phi
        real(dp) :: err
        integer :: i, j

        do j = 1, 2
            p = yan_params()
            x = yan_state()
            if (j == 2) then          ! larger jumps, correlated variance
                p%lambda = 3
                p%mu_j = -0.05_dp
                p%sigma_j = 0.15_dp
                p%theta_j = 0.04_dp
                p%sigma_v = 0.5_dp
                p%rho2 = -0.6_dp
                p%sigma_r = 0.15_dp
            end if
            err = 0
            do i = 1, 40
                phi = cmplx(0.37_dp*i, -mod(i, 2)*1.0_dp, dp)
                err = max(err, abs(log(paper_cf(p, x, phi, 0.6_dp, 0.3_dp)/yan_cf(p, x, phi, 0.6_dp, 0.3_dp))))
            end do
            print '(a,i0,a,es10.2)', 'his closed form for f against the quadrature, case ', j, ': max log error ', err
            call expect(err < 1.0e-10_dp, 'closed form against quadrature')
        end do
    end subroutine check_closed_form

    ! beta_r solves its ODE (Appendix 1); the printed xi_r does not
    subroutine check_beta_r()
        type(yan_params) :: p
        real(dp) :: b0, br, bd, bm, bp, d, xi, err, errp, s, h, bprm, bprp, bpr
        integer :: i

        p = yan_params()
        p%sigma_r = 0.2_dp
        h = 1.0e-4_dp
        err = 0
        errp = 0
        do i = 1, 10
            s = 0.3_dp*i
            call yan_loadings(p, s, b0, br, bd)
            call yan_loadings(p, s - h, b0, bm, bd)
            call yan_loadings(p, s + h, b0, bp, bd)
            d = (bp - bm)/(2*h)
            err = max(err, abs(d - (p%sigma_r**2*br**2/2 - p%kappa_r*br + 1)))
            xi = sqrt(p%kappa_r**2 + 2*p%sigma_r**2)
            bprm = printed_beta_r(p, xi, s - h)
            bprp = printed_beta_r(p, xi, s + h)
            bpr = printed_beta_r(p, xi, s)
            errp = max(errp, abs((bprp - bprm)/(2*h) - (p%sigma_r**2*bpr**2/2 - p%kappa_r*bpr + 1)))
        end do
        print '(a,es10.2,a,es10.2)', 'beta_r ODE residual: solved ', err, ', printed ', errp
        call expect(err < 1.0e-7_dp, 'beta_r ODE')
    end subroutine check_beta_r

    real(dp) function printed_beta_r(p, xi, t) result(b)
        type(yan_params), intent(in) :: p
        real(dp), intent(in) :: xi, t
        real(dp) :: e
        e = 1 - exp(-xi*t)
        b = 2*e/(2*xi - (xi - p%kappa_r)*e)
    end function printed_beta_r

    ! no jumps, sigma_S = 0, constant r and delta: futures options under Heston
    subroutine check_heston()
        type(yan_params) :: p
        type(yan_state) :: x
        type(heston_parameters) :: hp
        type(heston_result) :: hr
        real(dp) :: err, perr, c, pu, h0, k, b, g
        integer :: i, j

        p = yan_params()
        x = yan_state()
        p%sigma_s = 0
        p%lambda = 0
        p%sigma_r = 0
        p%sigma_d = 0
        p%sigma_v = 0.5_dp
        p%rho2 = -0.6_dp
        x%v = 0.06_dp
        hp = heston_parameters(x%v, p%kappa_v, p%theta_v/p%kappa_v, p%sigma_v, p%rho2)
        err = 0
        perr = 0
        do j = 1, 3
            h0 = yan_futures(p, x, 0.25_dp*j + 0.25_dp)
            b = yan_bond(p, x, 0.25_dp*j)
            g = h0*b
            do i = 1, 5
                k = 80 + 10*(i - 1)
                c = yan_option(p, x, qf_call, k, 0.25_dp*j, 0.25_dp*j + 0.25_dp)
                hr = heston_price(qf_call, h0, k, 0.25_dp*j, x%r, x%r, hp, 1.0e-12_dp)
                err = max(err, abs(c - hr%price))
                pu = yan_option(p, x, qf_put, k, 0.25_dp*j, 0.25_dp*j + 0.25_dp)
                perr = max(perr, abs(c - pu - (g - k*b)))
            end do
        end do
        print '(a,es10.2,a,es10.2)', 'Heston limit: max error against qf_heston ', err, '; put-call parity ', perr
        call expect(err < 1.0e-7_dp, 'Heston limit')
        call expect(perr < 1.0e-10_dp, 'put-call parity')
    end subroutine check_heston

    ! no jumps or stochastic variance and deterministic r (sigma_r = 0, r away
    ! from theta_r/kappa_r): ln H(T) is Gaussian with variance
    ! int_0^tau [sigma^2 + sigma_d^2 beta_d(m)^2 + 2 rho1 sigma_S sigma_d beta_d(m)] du,
    ! m = tau_f - u the futures maturity, sigma^2 = sigma_S^2 + V
    subroutine check_black()
        type(yan_params) :: p
        type(yan_state) :: x
        real(dp) :: tau, tf, var, h0, b, c, k, err, u, bd, d1, intr
        integer :: i, j

        p = yan_params()
        x = yan_state()
        p%lambda = 0
        p%sigma_v = 0
        p%theta_v = p%kappa_v*x%v
        p%sigma_r = 0
        x%r = 0.09_dp
        tau = 0.8_dp
        tf = 1.3_dp
        var = 0
        do i = 1, 20000
            u = (i - 0.5_dp)*tau/20000
            bd = -(1 - exp(-p%kappa_d*(tf - u)))/p%kappa_d
            var = var + tau/20000*(p%sigma_s**2 + x%v + p%sigma_d**2*bd**2 + 2*p%rho1*p%sigma_s*p%sigma_d*bd)
        end do
        ! deterministic r(t) = theta_r/kappa_r + (r0 - theta_r/kappa_r) exp(-kappa_r t)
        intr = p%theta_r/p%kappa_r*tau + (x%r - p%theta_r/p%kappa_r)*(1 - exp(-p%kappa_r*tau))/p%kappa_r
        b = exp(-intr)
        h0 = yan_futures(p, x, tf)
        err = abs(yan_bond(p, x, tau) - b)
        do j = 1, 5
            k = 80 + 10*(j - 1)
            d1 = (log(h0/k) + var/2)/sqrt(var)
            c = b*(h0*0.5_dp*erfc(-d1/sqrt(2.0_dp)) - k*0.5_dp*erfc(-(d1 - sqrt(var))/sqrt(2.0_dp)))
            err = max(err, abs(yan_option(p, x, qf_call, k, tau, tf) - c))
        end do
        print '(a,es10.2,a,f7.4)', 'Gaussian limit: max error against Black ', err, '; futures volatility ', &
            sqrt(var/tau)
        call expect(err < 1.0e-9_dp, 'Gaussian limit')
    end subroutine check_black

    ! every factor stochastic, with price and variance jumps: Euler Monte Carlo
    subroutine check_monte_carlo()
        integer, parameter :: npath = 200000, nstep = 400
        type(yan_params) :: p
        type(yan_state) :: x
        real(dp), parameter :: tau = 0.5_dp, tf = 0.75_dp
        real(dp) :: dt, l, r, d, v, z(4), dsc, rp, vp, b0, br, bd, h, ks(3), s1(4), s2(4), c, se, u, g, cf, &
            sxy(3), cv
        integer :: ip, k, i, nj, ij

        p = yan_params()
        x = yan_state()
        p%sigma_s = 0.15_dp
        p%lambda = 2
        p%mu_j = -0.04_dp
        p%sigma_j = 0.12_dp
        p%theta_j = 0.05_dp
        p%sigma_v = 0.4_dp
        p%rho2 = -0.5_dp
        p%sigma_r = 0.15_dp
        p%sigma_d = 0.3_dp
        p%kappa_d = 1.5_dp
        p%rho1 = 0.6_dp
        x%v = 0.05_dp
        ks = [85.0_dp, 100.0_dp, 120.0_dp]
        call yan_loadings(p, tf - tau, b0, br, bd)
        call seed()
        dt = tau/nstep
        s1 = 0
        s2 = 0
        sxy = 0
        do ip = 1, npath
            l = log(x%s)
            r = x%r
            d = x%delta
            v = x%v
            dsc = 0
            do k = 1, nstep
                call normal2(z(1), z(2))
                call normal2(z(3), z(4))
                rp = max(r, 0.0_dp)
                vp = max(v, 0.0_dp)
                dsc = dsc + rp*dt
                l = l + (rp - d - p%lambda*p%mu_j - p%sigma_s**2/2 - vp/2)*dt + p%sigma_s*sqrt(dt)*z(1) &
                    + sqrt(vp*dt)*z(2)
                d = d + (p%theta_d - p%kappa_d*d)*dt + p%sigma_d*sqrt(dt)*(p%rho1*z(1) + sqrt(1 - p%rho1**2)*z(3))
                v = v + (p%theta_v - p%kappa_v*vp)*dt + p%sigma_v*sqrt(vp*dt)*(p%rho2*z(2) + sqrt(1 - p%rho2**2)*z(4))
                call normal2(z(1), z(2))
                r = r + (p%theta_r - p%kappa_r*rp)*dt + p%sigma_r*sqrt(rp*dt)*z(1)
                ! Poisson number of jumps in the step
                call random_number(u)
                nj = 0
                g = exp(-p%lambda*dt)
                cf = g
                do while (u > cf)
                    nj = nj + 1
                    g = g*p%lambda*dt/nj
                    cf = cf + g
                end do
                do ij = 1, nj
                    call normal2(z(1), z(2))
                    l = l + log(1 + p%mu_j) - p%sigma_j**2/2 + p%sigma_j*z(1)
                    call random_number(u)
                    v = v - p%theta_j*log(max(u, 1.0e-300_dp))
                end do
                dsc = dsc - (rp - max(r, 0.0_dp))*dt/2    ! trapezoid
            end do
            h = exp(l + b0 + br*max(r, 0.0_dp) + bd*d)
            g = exp(-dsc)
            do i = 1, 3
                c = g*max(h - ks(i), 0.0_dp)
                s1(i) = s1(i) + c
                s2(i) = s2(i) + c*c
                sxy(i) = sxy(i) + c*g*h
            end do
            s1(4) = s1(4) + g*h
            s2(4) = s2(4) + (g*h)**2
        end do
        g = real(yan_cf(p, x, (0.0_dp, -1.0_dp), tau, tf - tau), dp)
        print '(a,2f10.4,a,f7.4,a)', 'Monte Carlo, every factor and jumps: G = E[disc H] formula, simulated ', g, &
            s1(4)/npath, ' (se ', sqrt((s2(4)/npath - (s1(4)/npath)**2)/npath), ')'
        call expect(abs(s1(4)/npath - g) < 4*sqrt((s2(4)/npath - (s1(4)/npath)**2)/npath) + 0.01_dp, 'G by Monte Carlo')
        print '(a)', '   strike   formula  simulated (control variate)     se'
        do i = 1, 3
            ! control variate disc H with known mean G
            cv = (sxy(i)/npath - s1(i)/npath*s1(4)/npath)/(s2(4)/npath - (s1(4)/npath)**2)
            c = s1(i)/npath - cv*(s1(4)/npath - g)
            se = sqrt(max(s2(i)/npath - (s1(i)/npath)**2 - cv**2*(s2(4)/npath - (s1(4)/npath)**2), 0.0_dp)/npath)
            print '(f9.0,2f10.4,f22.4)', ks(i), yan_option(p, x, qf_call, ks(i), tau, tf), c, se
            call expect(abs(c - yan_option(p, x, qf_call, ks(i), tau, tf)) < 4*se + 0.01_dp, 'option by Monte Carlo')
        end do
    end subroutine check_monte_carlo

    subroutine seed()
        integer :: n
        integer, allocatable :: sd(:)
        call random_seed(size=n)
        allocate(sd(n))
        sd = 2002
        call random_seed(put=sd)
    end subroutine seed

    subroutine normal2(z1, z2)
        real(dp), intent(out) :: z1, z2
        real(dp) :: u1, u2
        call random_number(u1)
        call random_number(u2)
        u1 = max(u1, 1.0e-300_dp)
        z1 = sqrt(-2*log(u1))*cos(6.283185307179586_dp*u2)
        z2 = sqrt(-2*log(u1))*sin(6.283185307179586_dp*u2)
    end subroutine normal2

end program test_yan
