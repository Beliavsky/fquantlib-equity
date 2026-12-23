program test_level_vol
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel
    use qf_level_vol
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none
    logical :: pass

    pass = .true.
    call check_build()
    call check_recovery()
    if (.not. pass) then
        print '(a)', 'test_level_vol: FAILED'
        error stop 1
    end if
    print '(a)', 'test_level_vol: all passed'

contains

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what

        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    real(dp) function normal()
        real(dp), save :: spare
        logical, save :: have = .false.
        real(dp) :: u1, u2, r

        if (have) then
            normal = spare
            have = .false.
            return
        end if
        call random_number(u1)
        call random_number(u2)
        u1 = max(u1, 1.0e-300_dp)
        r = sqrt(-2*log(u1))
        normal = r*cos(6.283185307179586_dp*u2)
        spare = r*sin(6.283185307179586_dp*u2)
        have = .true.
    end function normal

    ! a small panel: rolls, a missing price and a contract near expiry are
    ! dropped, d and the slope match a direct computation
    subroutine check_build()
        type(s97_panel) :: pn
        type(lv_data) :: dat
        real(dp) :: dref, sref, err, nanv
        integer :: i, j, nexp

        nanv = ieee_value(0.0_dp, ieee_quiet_nan)
        pn%n = 40
        pn%m = 2
        allocate(pn%date(40), pn%t(40), pn%r(40), pn%tau(40, 2), pn%tdel(40, 2), pn%y(40, 2))
        pn%r = 0
        do i = 1, 40
            write(pn%date(i), '(a,i2.2)') '2000-01-', min(i, 28)
            pn%t(i) = 2000 + (i - 1)*0.1_dp
            do j = 1, 2
                pn%tdel(i, j) = 2005.5_dp + j + merge(1.0_dp, 0.0_dp, i > 20)     ! roll at date 21
                pn%tau(i, j) = pn%tdel(i, j) - pn%t(i)
                pn%y(i, j) = log(50.0_dp) + 0.1_dp*sin(0.7_dp*i) + 0.05_dp*j
            end do
        end do
        pn%y(10, 2) = nanv
        pn%tau(30, 1) = 0.01_dp          ! near expiry: dropped with tau_min 0.02
        call lv_build(pn, [1, 2], 1.0_dp, 2, 0.35_dp, 0.02_dp, dat)
        ! dates 5..40 (t >= 2000.35 + start), minus the roll (21), the missing price (10 for column 2, and
        ! date 11 for both, since the previous day's slope is missing) and the near expiry (30, column 1)
        nexp = 0
        err = 0
        do i = 5, 40
            do j = 1, 2
                if (i == 21) cycle
                if (j == 2 .and. i == 10) cycle
                if (i == 11) cycle          ! the slope on date 10 needs column 2's missing price
                if (j == 1 .and. i == 30) cycle
                nexp = nexp + 1
            end do
        end do
        ! d of the return at date 12 uses date 11: mean of front log prices over t in [t11 - 1, t11]
        dref = pn%y(11, 1) - sum(pn%y(1:11, 1), mask=pn%t(1:11) >= pn%t(11) - 1.0_dp - 1.0e-12_dp) &
            /count(pn%t(1:11) >= pn%t(11) - 1.0_dp - 1.0e-12_dp)
        sref = (pn%y(11, 1) - pn%y(11, 2))/(pn%tau(11, 2) - pn%tau(11, 1))
        do i = 1, dat%n
            if (abs(dat%t(i) - pn%t(12)) < 1.0e-9_dp) err = max(err, abs(dat%d(i) - dref), abs(dat%slope(i) - sref))
        end do
        print '(a,2i5,a,es10.2)', 'build: returns kept, expected', dat%n, nexp, '; d and slope error', err
        call expect(dat%n == nexp .and. err < 1.0e-12_dp, 'panel to returns')
    end subroutine check_build

    ! simulate returns from the log form with level x maturity, fit, compare
    subroutine check_recovery()
        type(lv_data) :: dat
        type(lv_spec) :: sp
        type(lv_fit) :: res
        integer, parameter :: nd = 6000, nt = 3
        real(dp) :: truth(7), d, zmax, z, u
        real(dp), parameter :: taus(3) = [0.05_dp, 0.4_dp, 1.0_dp]
        integer :: i, j, m

        call random_seed(put=[(97*i + 13, i = 1, 64)])
        sp%level = .true.
        sp%inter = .true.
        sp%student = .false.
        sp%kappa = 2
        truth = [log(0.0003_dp), 0.8_dp, log(2.5_dp), -0.3_dp, 2.0_dp, 0.5_dp, 0.0_dp]
        dat%n = nd*nt
        dat%ndates = nd
        allocate(dat%r(dat%n), dat%tau(dat%n), dat%d(dat%n), dat%slope(dat%n), dat%t(dat%n), dat%date(dat%n), &
            dat%tenor(dat%n), dat%date_str(nd))
        dat%date_str = '2000-01-01'
        d = 0
        m = 0
        do i = 1, nd
            d = 0.995_dp*d + 0.03_dp*normal()          ! persistent level deviation
            do j = 1, nt
                m = m + 1
                call random_number(u)
                dat%tau(m) = taus(j) + 0.1_dp*u
                dat%d(m) = d
                dat%slope(m) = 0
                dat%t(m) = 2000 + i/252.0_dp
                dat%date(m) = i
                dat%tenor(m) = j
                dat%r(m) = sqrt(exp(lv_logh(sp, truth(1:6), dat%tau(m), d, 0.0_dp, dat%t(m))))*normal()
            end do
        end do
        call lv_prepare(dat)
        call lv_fit_model(sp, dat, lv_start(sp, dat), res, se=.true.)
        zmax = 0
        print '(a,l2)', 'level-volatility recovery from 6000 simulated dates x 3 tenors, converged', res%converged
        do i = 1, 6
            z = (res%theta(i) - truth(i))/res%se_cluster(i)
            zmax = max(zmax, abs(z))
            print '(4x,a8,3f11.5,f7.2)', res%names(i), truth(i), res%theta(i), res%se_cluster(i), z
        end do
        call expect(zmax < 4 .and. res%converged, 'level-volatility recovery')
    end subroutine check_recovery
end program test_level_vol
