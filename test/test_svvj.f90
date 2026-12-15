program test_svvj
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid
    use qf_heston, only: heston_parameters, heston_result, heston_price_strip, bates_jumps, bates_price_strip
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_svvj, only: svvj_parameters, svvj_result, svvj_vix_future_result, svvj_vix_option_result, svvj_valid, &
        svvj_heston, svvj_cf, svvj_price_strip, svvj_variance_laplace, svvj_jump_atom, svvj_jump_density, &
        svvj_vix_future, svvj_vix_option_strip
    use, intrinsic :: iso_fortran_env, only: int64
    implicit none
    type(svvj_parameters), parameter :: m1 = svvj_parameters(0.04_dp, 3.0_dp, 0.03_dp, 0.5_dp, -0.7_dp, 2.0_dp, &
        0.05_dp)
    real(dp), parameter :: gs = 0.5_dp**2/6                  ! sigma^2/(2 kappa) of m1
    real(dp) :: worst

    worst = 0
    call cf_checks()
    call heston_limit()
    call jump_law_checks()
    call monte_carlo()
    call parity_and_inputs()
    call svcj_checks()
    print '(a,es10.3)', 'test_svvj passed, worst relative error ', worst
contains
    subroutine check(name, got, want, tol)
        character(*), intent(in) :: name
        real(dp), intent(in) :: got, want, tol
        real(dp) :: e

        e = abs(got - want)/max(abs(want), tiny(1.0_dp))
        if (.not. (e <= tol)) then
            print '(a,3es24.16)', name, got, want, e
            error stop 'test_svvj'
        end if
        worst = max(worst, e)
    end subroutine check

    ! Closed-form jump integral against mpmath quadrature of
    ! lambda int_0^T [1/(1 - eta B(s)) - 1] ds times Heston's transform.
    subroutine cf_checks()
        real(dp), parameter :: ur(5) = [0.01_dp, 3.0_dp, 40.0_dp, 1.0_dp, 7.0_dp], ui(5) = [-0.5_dp, -0.5_dp, &
            -0.5_dp, -1.0_dp, -0.2_dp]
        real(dp), parameter :: re05(5) = [0.99688746691938827_dp, 0.89573141927208557_dp, &
            -0.0096074683771576391_dp, 0.98848537497084606_dp, 0.59498184066344653_dp]
        real(dp), parameter :: im05(5) = [1.6437460257799201e-6_dp, 0.015210444812900334_dp, &
            -0.0032174760954736566_dp, 0.012535377915677842_dp, 0.075405492528299062_dp]
        real(dp), parameter :: re2(5) = [0.9859416229220103_dp, 0.62528188566679867_dp, &
            -1.5161501006011935e-6_dp, 0.95036784170574709_dp, 0.11978246823122972_dp]
        real(dp), parameter :: im2(5) = [1.2805056044223106e-5_dp, 0.072767301372606332_dp, &
            -6.4841336975524119e-7_dp, 0.054986078495246588_dp, 0.09867229319182111_dp]
        complex(dp) :: phi
        integer :: i, st

        do i = 1, 5
            call svvj_cf(cmplx(ur(i), ui(i), dp), m1, 0.5_dp, phi, st)
            if (st /= qf_ok) error stop 'cf status'
            if (abs(phi - cmplx(re05(i), im05(i), dp)) > 1.0e-13_dp*abs(cmplx(re05(i), im05(i), dp))) then
                print *, i, phi
                error stop 'cf T = 0.5'
            end if
            call svvj_cf(cmplx(ur(i), ui(i), dp), m1, 2.0_dp, phi, st)
            if (st /= qf_ok) error stop 'cf status'
            if (abs(phi - cmplx(re2(i), im2(i), dp)) > 1.0e-13_dp*abs(cmplx(re2(i), im2(i), dp))) then
                print *, i, phi
                error stop 'cf T = 2'
            end if
        end do
        ! Martingale: phi(-i) = 1.
        call svvj_cf((0.0_dp, -1.0_dp), m1, 2.0_dp, phi, st)
        if (abs(phi - 1) > 1.0e-14_dp) error stop 'phi(-i) = 1'
    end subroutine cf_checks

    ! lambda = 0 is Heston for SPX options, VIX futures and VIX options.
    subroutine heston_limit()
        type(svvj_parameters) :: m0
        type(heston_parameters) :: h
        type(svvj_result) :: sv(5)
        type(heston_result) :: hv(5)
        type(svvj_vix_future_result) :: sf
        type(heston_vix_future_result) :: hf
        type(svvj_vix_option_result) :: so(4)
        type(heston_vix_option_result) :: ho(4)
        real(dp), parameter :: k(5) = [4000.0_dp, 4600.0_dp, 5000.0_dp, 5400.0_dp, 6000.0_dp]
        real(dp), parameter :: vk(4) = [15.0_dp, 20.0_dp, 25.0_dp, 35.0_dp]
        integer, parameter :: side(5) = [qf_put, qf_put, qf_call, qf_call, qf_call]
        integer, parameter :: vside(4) = [qf_put, qf_call, qf_call, qf_call]
        integer :: calls, nf, i
        integer(int64) :: ne

        m0 = m1
        m0%lambda = 0
        h = svvj_heston(m0)
        call svvj_price_strip(side, 5000.0_dp, k, 0.5_dp, 0.04_dp, 0.01_dp, m0, sv, calls, 1.0e-12_dp)
        call heston_price_strip(side, 5000.0_dp, k, 0.5_dp, 0.04_dp, 0.01_dp, h, hv, ne, nf, 1.0e-12_dp)
        if (any(sv%status /= qf_ok) .or. any(hv%status /= qf_ok)) error stop 'Heston limit status'
        if (maxval(abs(sv%price - hv%price)) > 1.0e-8_dp) error stop 'Heston limit, SPX'
        sf = svvj_vix_future(m0, 0.13_dp)
        hf = heston_vix_future(h, 0.13_dp)
        call check('Heston limit, future', sf%price, hf%price, 1.0e-12_dp)
        call check('Heston limit, E VIX^2', sf%expected_square, hf%expected_square, 1.0e-13_dp)
        call svvj_vix_option_strip(vside, m0, vk, 0.13_dp, 0.04_dp, so)
        call heston_vix_option_strip(vside, h, vk, 0.13_dp, 0.04_dp, ho)
        do i = 1, 4
            if (so(i)%status /= qf_ok) error stop 'Heston limit, option status'
            call check('Heston limit, option', so(i)%price, ho(i)%price, 1.0e-13_dp)
        end do
    end subroutine heston_limit

    ! The atom and density of the jump part against mpmath (hyp1f1, no Kummer
    ! transformation), including eta at sigma^2/(2 kappa), where nu is infinite;
    ! total mass 1 and the Laplace transform by quadrature.
    subroutine jump_law_checks()
        type(svvj_parameters) :: m
        real(dp), parameter :: etas(4) = [0.05_dp, 0.0416666666666667_dp, 0.01_dp, 0.3_dp]
        real(dp), parameter :: ts(4) = [0.5_dp, 0.5_dp, 2.0_dp, 0.13_dp]
        real(dp), parameter :: ys(3) = [0.001_dp, 0.05_dp, 0.4_dp]
        real(dp), parameter :: atoms(4) = [0.57427299306507409_dp, 0.59576247301206174_dp, &
            0.74078223692576096_dp, 0.7770313418086998_dp]
        real(dp), parameter :: dens(3,4) = reshape([6.7278355638611221_dp, 3.1027951940221744_dp, &
            0.0081673313589121304_dp, 7.2746926966147588_dp, 2.9991569862710675_dp, 0.0033360467421212164_dp, &
            11.225024706220662_dp, 1.2678537133665581_dp, 5.7795969188914464e-5_dp, 0.76976535337058451_dp, &
            0.6491844823452755_dp, 0.19293754215403515_dp], [3, 4])
        real(dp) :: mass, lap, s, y, f, lx, w, c
        integer :: i, j

        do i = 1, 4
            m = m1
            m%eta = etas(i)
            call check('atom', svvj_jump_atom(m, ts(i)), atoms(i), 1.0e-13_dp)
            do j = 1, 3
                call check('density', svvj_jump_density(m, ts(i), ys(j)), dens(j,i), 1.0e-12_dp)
            end do
            ! Trapezoid in t = ln y converges geometrically for this integrand.
            s = 7
            mass = svvj_jump_atom(m, ts(i))
            lap = mass
            do j = -6000, 1000
                y = exp(0.01_dp*j)
                f = svvj_jump_density(m, ts(i), y)*y*0.01_dp
                mass = mass + f
                lap = lap + exp(-s*y)*f
            end do
            call check('mass', mass, 1.0_dp, 1.0e-12_dp)
            ! E exp(-s v_T) = CIR transform x E exp(-s Y).
            w = exp(-m%kappa*ts(i))
            c = m%sigma**2*(1 - w)/(4*m%kappa)
            lx = exp(-s*m%v0*w/(1 + 2*c*s))*(1 + 2*c*s)**(-2*m%kappa*m%theta/m%sigma**2)
            call check('Laplace', svvj_variance_laplace(m, ts(i), s), lx*lap, 1.0e-12_dp)
        end do
        ! eta exactly at sigma^2/(2 kappa) is continuous with the nearby value.
        m = m1
        m%eta = gs
        call check('eta = sigma^2/(2 kappa)', svvj_jump_density(m, 0.5_dp, 0.05_dp), dens(2,2), 1.0e-12_dp)
    end subroutine jump_law_checks

    ! Exact simulation of v_T (noncentral chi-square transitions between jump
    ! times, 4e6 paths, scratch script): undiscounted futures and options.
    subroutine monte_carlo()
        real(dp), parameter :: vk(4) = [15.0_dp, 20.0_dp, 25.0_dp, 35.0_dp]
        real(dp), parameter :: t(2) = [0.13_dp, 0.5_dp]
        real(dp), parameter :: fut(2) = [20.81487732076198_dp, 22.043190915055547_dp]
        real(dp), parameter :: fut_se(2) = [0.0038727555143540475_dp, 0.005029982805768926_dp]
        real(dp), parameter :: call_mc(4,2) = reshape([6.54934849340796_dp, 3.426940387346362_dp, &
            1.578561025393991_dp, 0.2724596752006453_dp, 8.09110199768482_dp, 5.0538012868753235_dp, &
            2.9246720650732643_dp, 0.7597719061776648_dp], [4, 2])
        real(dp), parameter :: call_se(4,2) = reshape([0.0034576501155218525_dp, 0.002747419211391051_dp, &
            0.00196115246603592_dp, 0.0008257258682337792_dp, 0.0044858570610539494_dp, &
            0.003724670907215323_dp, 0.0028850211189236238_dp, 0.0014334452496658817_dp], [4, 2])
        real(dp), parameter :: put_mc(4,2) = reshape([0.734471172645982_dp, 2.612063066584384_dp, &
            5.7636837046320135_dp, 14.457582354438665_dp, 1.0479110826292684_dp, 3.0106103718197734_dp, &
            5.881481150017715_dp, 13.716580991122115_dp], [4, 2])
        real(dp), parameter :: put_se(4,2) = reshape([0.0007985857594679827_dp, 0.0017245991614167554_dp, &
            0.0025696231507893685_dp, 0.0035138096645346783_dp, 0.0009687297779803299_dp, &
            0.0019544932160334215_dp, 0.0028942503864372287_dp, 0.0042467906608580335_dp], [4, 2])
        type(svvj_vix_future_result) :: f
        type(svvj_vix_option_result) :: c(4), p(4)
        integer :: i, j

        do i = 1, 2
            f = svvj_vix_future(m1, t(i))
            if (f%status /= qf_ok) error stop 'future status'
            if (abs(f%price - fut(i)) > 4*fut_se(i)) then
                print *, f%price, fut(i), fut_se(i)
                error stop 'future vs Monte Carlo'
            end if
            call svvj_vix_option_strip([(qf_call, j = 1, 4)], m1, vk, t(i), 0.0_dp, c)
            call svvj_vix_option_strip([(qf_put, j = 1, 4)], m1, vk, t(i), 0.0_dp, p)
            do j = 1, 4
                if (c(j)%status /= qf_ok .or. p(j)%status /= qf_ok) error stop 'option status'
                if (abs(c(j)%price - call_mc(j,i)) > 4*call_se(j,i) .or. abs(p(j)%price - put_mc(j,i)) > &
                    4*put_se(j,i)) then
                    print *, t(i), vk(j), c(j)%price, call_mc(j,i), p(j)%price, put_mc(j,i)
                    error stop 'option vs Monte Carlo'
                end if
            end do
        end do
    end subroutine monte_carlo

    subroutine parity_and_inputs()
        type(svvj_parameters) :: m
        type(svvj_vix_option_result) :: c(6), p(6)
        type(svvj_result) :: sv(2)
        real(dp) :: vk(6), df
        integer :: j, calls

        ! Strong jumps, below Feller (2 kappa theta/sigma^2 = 0.36).
        m = svvj_parameters(0.02_dp, 1.5_dp, 0.03_dp, 0.5_dp, -0.8_dp, 5.0_dp, 0.08_dp)
        vk = [8.0_dp, 14.0_dp, 20.0_dp, 30.0_dp, 50.0_dp, 80.0_dp]
        call svvj_vix_option_strip([(qf_call, j = 1, 6)], m, vk, 0.25_dp, 0.03_dp, c)
        call svvj_vix_option_strip([(qf_put, j = 1, 6)], m, vk, 0.25_dp, 0.03_dp, p)
        df = exp(-0.03_dp*0.25_dp)
        do j = 1, 6
            if (c(j)%status /= qf_ok .or. p(j)%status /= qf_ok) error stop 'parity status'
            if (abs(c(j)%price - p(j)%price - df*(c(j)%futures - vk(j))) > 1.0e-12_dp*c(j)%futures) then
                print *, vk(j), c(j)%price - p(j)%price - df*(c(j)%futures - vk(j))
                error stop 'VIX put-call parity'
            end if
        end do
        call svvj_price_strip([qf_call, qf_put], 100.0_dp, [100.0_dp, 100.0_dp], 1.0_dp, 0.02_dp, 0.0_dp, m, sv, calls)
        if (any(sv%status /= qf_ok)) error stop 'SPX strip below Feller'
        if (abs(sv(1)%price - sv(2)%price - (100 - 100*exp(-0.02_dp))) > 1.0e-9_dp*100) error stop 'SPX parity'

        m = m1
        m%eta = -0.1_dp
        if (svvj_valid(m)) error stop 'negative eta'
        call svvj_vix_option_strip([qf_call], m, [20.0_dp], 0.1_dp, 0.0_dp, c(1:1))
        if (c(1)%status /= qf_invalid) error stop 'invalid model'
    end subroutine parity_and_inputs
    ! Correlated price jumps (SVCJ): the CF against mpmath, Bates at eta = 0,
    ! and the VIX^2 shift against the log contract from the CF itself.
    subroutine svcj_checks()
        type(svvj_parameters) :: m
        real(dp), parameter :: ur(5) = [0.01_dp, 3.0_dp, 40.0_dp, 1.0_dp, 7.0_dp], ui(5) = [-0.5_dp, -0.5_dp, &
            -0.5_dp, -1.0_dp, -0.2_dp]
        complex(dp), parameter :: ref05(5) = [(0.99410657424975998_dp, 5.6842684412796786e-6_dp), &
            (0.81803166390133372_dp, 0.046278493941143042_dp), (-6.0410571788737334e-5_dp, 0.0082381715344681663_dp), &
            (0.97959982769676137_dp, 0.023862290208620102_dp), (0.39333919811824611_dp, 0.18262996450340034_dp)]
        complex(dp), parameter :: ref2(5) = [(0.97523136138066467_dp, 3.2735080589315299e-5_dp), &
            (0.43602227403043909_dp, 0.13438362639759345_dp), (-5.1188906480967066e-7_dp, 6.6965484572857999e-7_dp), &
            (0.91707171676299379_dp, 0.095375418012648231_dp), (-0.020460075374148767_dp, 0.050179347890559658_dp)]
        real(dp), parameter :: k(5) = [4000.0_dp, 4600.0_dp, 5000.0_dp, 5400.0_dp, 6000.0_dp]
        integer, parameter :: side(5) = [qf_put, qf_put, qf_call, qf_call, qf_call]
        type(svvj_result) :: sv(5)
        type(heston_result) :: bv(5)
        type(svvj_vix_future_result) :: f
        complex(dp) :: phi, up, dn
        real(dp) :: tau, h, elog
        integer :: i, st, calls, nf
        integer(int64) :: ne

        m = m1
        m%mu_j = -0.05_dp
        m%rho_j = -1.5_dp
        m%delta_j = 0.07_dp
        do i = 1, 5
            call svvj_cf(cmplx(ur(i), ui(i), dp), m, 0.5_dp, phi, st)
            if (st /= qf_ok .or. abs(phi - ref05(i)) > 1.0e-12_dp*abs(ref05(i))) then
                print *, i, phi, ref05(i)
                error stop 'SVCJ cf T = 0.5'
            end if
            call svvj_cf(cmplx(ur(i), ui(i), dp), m, 2.0_dp, phi, st)
            if (st /= qf_ok .or. abs(phi - ref2(i)) > 1.0e-12_dp*abs(ref2(i))) then
                print *, i, phi, ref2(i)
                error stop 'SVCJ cf T = 2'
            end if
        end do
        call svvj_cf((0.0_dp, -1.0_dp), m, 2.0_dp, phi, st)
        if (abs(phi - 1) > 1.0e-14_dp) error stop 'SVCJ phi(-i) = 1'

        ! VIX_0^2 = (2/tau) E[-ln(S_tau/F_tau)], E ln = -i phi'(0) by central
        ! differences, against the shifted beta at maturity 0.
        tau = 30.0_dp/365
        h = 1.0e-5_dp
        call svvj_cf(cmplx(h, 0.0_dp, dp), m, tau, up, st)
        call svvj_cf(cmplx(-h, 0.0_dp, dp), m, tau, dn, st)
        elog = aimag(up - dn)/(2*h)
        f = svvj_vix_future(m, 0.0_dp)
        call check('SVCJ VIX^2 vs log contract', f%expected_square, -2/tau*elog*1.0e4_dp, 1.0e-8_dp)
        m%lambda = 0.0_dp
        f = svvj_vix_future(m, 0.0_dp)
        if (abs(f%expected_square - 1.0e4_dp*(-2/tau*elog)) < 1) error stop 'price jumps move VIX^2'

        ! eta = 0, rho_j = 0: Heston with Merton jumps (Bates).
        m = m1
        m%eta = 0
        m%mu_j = -0.1_dp
        m%delta_j = 0.15_dp
        call svvj_price_strip(side, 5000.0_dp, k, 0.5_dp, 0.04_dp, 0.01_dp, m, sv, calls, 1.0e-12_dp)
        call bates_price_strip(side, 5000.0_dp, k, 0.5_dp, 0.04_dp, 0.01_dp, svvj_heston(m), &
            bates_jumps(m%lambda, m%mu_j, m%delta_j), bv, ne, nf, 1.0e-12_dp)
        if (any(sv%status /= qf_ok) .or. any(bv%status /= qf_ok)) error stop 'Bates limit status'
        if (maxval(abs(sv%price - bv%price)) > 1.0e-7_dp) then
            print *, sv%price - bv%price
            error stop 'Bates limit'
        end if

        m = m1
        m%eta = 0.2_dp
        m%rho_j = 5
        if (svvj_valid(m)) error stop 'eta rho_j >= 1'
        m%rho_j = 4.9_dp
        if (.not. svvj_valid(m)) error stop 'eta rho_j < 1'
    end subroutine svcj_checks
end program test_svvj
