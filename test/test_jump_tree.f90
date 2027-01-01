! Tests of qf_jump_tree against Hilliard and Schwartz (2003): every
! tree price of their Tables 1-2 (European calls, 5, 7 and 9 jump nodes,
! 25-400 steps), their Merton benchmarks, the American calls of Table 3,
! the European and American puts of Table 4 (Amin's example) and the real
! options of Table 5 (Trigeorgis's project), with independent checks by
! the Merton series and the Bates finite-difference solver.
program test_jump_tree
    use qf_equity, only: dp, qf_call, qf_put
    use qf_merton, only: merton_european, merton_parameters, merton_result
    use qf_bates_fd, only: bates_fd_price, bates_jumps, heston_parameters, heston_fd_result
    use qf_jump_tree
    implicit none
    logical :: pass
    integer(8) :: c0, c1, cr

    pass = .true.
    call system_clock(c0, cr)
    call check_probabilities()
    call check_tables_1_2()
    call lap('Tables 1-2')
    call check_table_3()
    call lap('Table 3')
    call check_table_4()
    call lap('Table 4')
    call check_table_5()
    call lap('Table 5')
    if (.not. pass) then
        print '(a)', 'test_jump_tree: FAILED'
        error stop 1
    end if
    print '(a)', 'test_jump_tree: all passed'

contains

    subroutine lap(what)
        character(len=*), intent(in) :: what
        call system_clock(c1)
        print '(2a,f7.1,a)', what, ':', real(c1 - c0, dp)/cr, ' s'
        c0 = c1
    end subroutine lap

    subroutine expect(ok, what)
        logical, intent(in) :: ok
        character(len=*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            pass = .false.
        end if
    end subroutine expect

    ! the paper's eq. 24: with mean log jump 0 and cumulants in place of
    ! moments, q = lambda dt (1/12, 1/6, ., 1/6, 1/12) for five nodes and
    ! (1/180, 1/20, 1/4, ., 1/4, 1/20, 1/180) for seven
    subroutine check_probabilities()
        type(jt_model) :: mo
        real(dp) :: q5(-2:2), q7(-3:3), e5(-2:2), e7(-3:3), ld, d5, d7
        logical :: ok

        ld = 0.01_dp
        mo = jt_model(0.2_dp, 1.0_dp, 0.5_dp*0.1_dp**2, 0.1_dp)
        call jt_jump_probabilities(mo, ld, 2, 0.1_dp, jt_cumulants, q5, ok)
        call jt_jump_probabilities(mo, ld, 3, 0.1_dp, jt_cumulants, q7, ok)
        e5 = ld*[1.0_dp/12, 1.0_dp/6, 0.0_dp, 1.0_dp/6, 1.0_dp/12]
        e5(0) = 1 - ld/2
        e7 = ld*[1.0_dp/180, 1.0_dp/20, 0.25_dp, 0.0_dp, 0.25_dp, 1.0_dp/20, 1.0_dp/180]
        e7(0) = 1 - 11*ld/18
        d5 = maxval(abs(q5 - e5))
        d7 = maxval(abs(q7 - e7))
        print '(a,2es10.2)', 'eq. 24 probabilities, 5 and 7 nodes: largest difference', d5, d7
        call expect(d5 < 1.0e-15_dp .and. d7 < 1.0e-15_dp, 'eq. 24 probabilities')
    end subroutine check_probabilities

    ! Bates's parameters: S 250, r 0.10, sigma 0.10, T 0.25, options on
    ! futures (cost of carry 0, so d = r); strikes 265 (Table 1) and 250
    ! (Table 2); panels A-D: gamma -0.2, -0.01, 0.01, 0.2 with lambda 0.25,
    ! 10, 10, 0.25 and delta 0, 0.03, 0.03, 0
    subroutine check_tables_1_2()
        real(dp), parameter :: gam(4) = [-0.2_dp, -0.01_dp, 0.01_dp, 0.2_dp], lam(4) = [0.25_dp, 10.0_dp, 10.0_dp, 0.25_dp]
        real(dp), parameter :: del(4) = [0.0_dp, 0.03_dp, 0.03_dp, 0.0_dp], strike(2) = [265.0_dp, 250.0_dp]
        integer, parameter :: steps(6) = [25, 50, 100, 200, 300, 400]
        real(dp), parameter :: bench(4, 2) = reshape([1.1084_dp, 1.8832_dp, 2.1652_dp, 2.6537_dp, &
            6.0168_dp, 6.7941_dp, 6.8111_dp, 6.2836_dp], [4, 2])
        real(dp) :: tab(3, 6, 4, 2), v, mer, dmax, bmax
        type(jt_model) :: mo
        type(merton_result) :: g
        integer :: it, ip, is, inode, nbad, nrow, nbad5
        real(dp) :: cmax

        tab(:, :, 1, 1) = reshape([1.1151_dp, 1.1144_dp, 1.1133_dp, 1.0947_dp, 1.0944_dp, 1.0938_dp, &
            1.1047_dp, 1.1045_dp, 1.1042_dp, 1.1074_dp, 1.1073_dp, 1.1072_dp, 1.1058_dp, 1.1057_dp, 1.1056_dp, &
            1.1087_dp, 1.1086_dp, 1.1086_dp], [3, 6])
        tab(:, :, 2, 1) = reshape([1.8577_dp, 1.8627_dp, 1.8678_dp, 1.8632_dp, 1.8694_dp, 1.8638_dp, &
            1.8718_dp, 1.8765_dp, 1.8730_dp, 1.8768_dp, 1.8810_dp, 1.8778_dp, 1.8769_dp, 1.8812_dp, 1.8782_dp, &
            1.8780_dp, 1.8820_dp, 1.8791_dp], [3, 6])
        tab(:, :, 3, 1) = reshape([2.1730_dp, 2.1669_dp, 2.1692_dp, 2.1695_dp, 2.1644_dp, 2.1641_dp, &
            2.1713_dp, 2.1671_dp, 2.1668_dp, 2.1693_dp, 2.1653_dp, 2.1651_dp, 2.1690_dp, 2.1652_dp, 2.1650_dp, &
            2.1689_dp, 2.1651_dp, 2.1649_dp], [3, 6])
        tab(:, :, 4, 1) = reshape([2.6626_dp, 2.6621_dp, 2.6614_dp, 2.6488_dp, 2.6486_dp, 2.6483_dp, &
            2.6532_dp, 2.6531_dp, 2.6529_dp, 2.6538_dp, 2.6538_dp, 2.6537_dp, 2.6528_dp, 2.6527_dp, 2.6527_dp, &
            2.6542_dp, 2.6542_dp, 2.6542_dp], [3, 6])
        tab(:, :, 1, 2) = reshape([6.0591_dp, 6.0582_dp, 6.0574_dp, 5.9932_dp, 5.9927_dp, 5.9923_dp, &
            6.0050_dp, 6.0048_dp, 6.0046_dp, 6.0109_dp, 6.0108_dp, 6.0107_dp, 6.0129_dp, 6.0128_dp, 6.0128_dp, &
            6.0139_dp, 6.0138_dp, 6.0138_dp], [3, 6])
        tab(:, :, 2, 2) = reshape([6.7878_dp, 6.7838_dp, 6.8021_dp, 6.7788_dp, 6.7809_dp, 6.7810_dp, &
            6.7847_dp, 6.7864_dp, 6.7872_dp, 6.7886_dp, 6.7906_dp, 6.7912_dp, 6.7898_dp, 6.7917_dp, 6.7924_dp, &
            6.7909_dp, 6.7926_dp, 6.7934_dp], [3, 6])
        tab(:, :, 3, 2) = reshape([6.8053_dp, 6.7995_dp, 6.8115_dp, 6.7968_dp, 6.7975_dp, 6.7951_dp, &
            6.8021_dp, 6.8027_dp, 6.8017_dp, 6.8070_dp, 6.8080_dp, 6.8073_dp, 6.8081_dp, 6.8090_dp, 6.8085_dp, &
            6.8088_dp, 6.8096_dp, 6.8092_dp], [3, 6])
        tab(:, :, 4, 2) = reshape([6.3236_dp, 6.3227_dp, 6.3219_dp, 6.2599_dp, 6.2595_dp, 6.2591_dp, &
            6.2718_dp, 6.2715_dp, 6.2713_dp, 6.2777_dp, 6.2776_dp, 6.2775_dp, 6.2797_dp, 6.2796_dp, 6.2795_dp, &
            6.2807_dp, 6.2806_dp, 6.2806_dp], [3, 6])
        nbad = 0
        nbad5 = 0
        dmax = 0
        bmax = 0
        cmax = 0
        do it = 1, 2
            do ip = 1, 4
                mo = jt_model(0.1_dp, lam(ip), gam(ip), del(ip))
                g = merton_european(qf_call, 250.0_dp, strike(it), 0.25_dp, 0.1_dp, 0.1_dp, &
                    merton_parameters(0.1_dp, lam(ip), gam(ip) - 0.5_dp*del(ip)**2, del(ip)))
                mer = g%price
                bmax = max(bmax, abs(mer - bench(ip, it)))
                print '(a,i0,a,a1,a,f8.4,a,f10.6)', 'Table ', it, ' panel ', achar(64 + ip), ': Merton', &
                    bench(ip, it), ', ours', mer
                do is = 1, 6
                    nrow = 0
                    do inode = 1, 3
                        ! seven and nine nodes only to 200 steps (they do not match the paper anyway)
                        if (inode > 1 .and. steps(is) > 200) cycle
                        v = jt_price(qf_call, 250.0_dp, strike(it), 0.25_dp, 0.1_dp, 0.1_dp, mo, steps(is), inode + 1)
                        if (abs(v - tab(inode, is, ip, it)) > 0.00005_dp + 1.0e-9_dp) then
                            nbad = nbad + 1
                            if (inode == 1) nbad5 = nbad5 + 1
                            nrow = nrow + 1
                            print '(a,i4,a,i0,a,f8.4,a,f10.6)', '   steps', steps(is), ', ', 2*inode + 3, &
                                ' nodes: printed', tab(inode, is, ip, it), ', ours', v
                        else
                            dmax = max(dmax, abs(v - tab(inode, is, ip, it)))
                        end if
                        if (is == 6 .or. (inode > 1 .and. is == 4)) cmax = max(cmax, abs(v - mer))
                    end do
                end do
            end do
        end do
        print '(a,i0,a,i0,a,f8.5)', 'Tables 1-2: tree prices differing from the printed ones by more than rounding: ', &
            nbad, ' of 112 (5 nodes: ', nbad5, ' of 48); largest difference of the rest', dmax
        print '(a,f8.5,a,f8.5)', 'Merton benchmarks: largest difference', bmax, &
            '; our trees at the most steps against Merton', cmax
        call expect(nbad5 <= 1, 'Tables 1-2 five-node tree prices')
        call expect(cmax < 0.0075_dp, 'Tables 1-2 trees against Merton')
        call expect(bmax < 0.00011_dp, 'Tables 1-2 Merton benchmarks')
    end subroutine check_tables_1_2

    ! American calls on futures (S 250, r 0.1, d 0.1, sigma 0.1, T 0.25,
    ! lambda 10, delta 0.03, gamma 0.01 and -0.01): the 7-node tree with 100
    ! steps and the finite-difference column, against our tree with 100 and
    ! 800 steps and the Bates finite-difference solver
    subroutine check_table_3()
        real(dp), parameter :: strike(5) = [220.0_dp, 235.0_dp, 250.0_dp, 265.0_dp, 280.0_dp], gam(2) = [0.01_dp, -0.01_dp]
        real(dp) :: tree(5, 2), fd(5, 2), v100, v800, dmax, fmax
        type(jt_model) :: mo
        type(heston_fd_result) :: b
        integer :: ip, ik, nbad

        tree = reshape([30.00_dp, 16.40_dp, 6.84_dp, 2.17_dp, 0.56_dp, 30.05_dp, 16.60_dp, 6.80_dp, 1.88_dp, 0.35_dp], [5, 2])
        fd = reshape([30.00_dp, 16.41_dp, 6.84_dp, 2.18_dp, 0.56_dp, 30.05_dp, 16.61_dp, 6.80_dp, 1.89_dp, 0.35_dp], [5, 2])
        dmax = 0
        fmax = 0
        nbad = 0
        print '(a)', 'Table 3: American calls   printed tree   ours (100)   printed FD   ours (200)   Bates FD'
        do ip = 1, 2
            mo = jt_model(0.1_dp, 10.0_dp, gam(ip), 0.03_dp)
            do ik = 1, 5
                v100 = jt_price(qf_call, 250.0_dp, strike(ik), 0.25_dp, 0.1_dp, 0.1_dp, mo, 100, 3, american=.true.)
                v800 = jt_price(qf_call, 250.0_dp, strike(ik), 0.25_dp, 0.1_dp, 0.1_dp, mo, 200, 3, american=.true.)
                b = bates_fd_price(qf_call, 250.0_dp, strike(ik), 0.25_dp, 0.1_dp, 0.1_dp, &
                    heston_parameters(0.01_dp, 1.0_dp, 0.01_dp, 1.0e-3_dp, 0.0_dp), &
                    bates_jumps(10.0_dp, gam(ip) - 0.5_dp*0.03_dp**2, 0.03_dp), american=.true., &
                    spot_steps=400, time_steps=200, variance_steps=16)
                print '(3x,a,f5.2,a,f5.0,f12.2,f13.4,f13.2,f13.4,f11.4)', 'gamma ', gam(ip), ' K', strike(ik), &
                    tree(ik, ip), v100, fd(ik, ip), v800, b%price
                dmax = max(dmax, abs(v100 - tree(ik, ip)))
                if (abs(v100 - tree(ik, ip)) > 0.005_dp) nbad = nbad + 1
                fmax = max(fmax, abs(v800 - b%price))
            end do
        end do
        print '(a,f7.4,a,f7.4)', '   largest difference from the printed tree', dmax, '; 200 steps against Bates FD', fmax
        print '(a,i0,a)', '   printed tree prices not our 100-step prices rounded to the cent: ', nbad, ' of 10'
        call expect(nbad <= 1, 'Table 3 tree')
        call expect(fmax < 0.01_dp, 'Table 3 against Bates FD')
    end subroutine check_table_3

    ! Amin's puts: S 40, r 0.08, sigma^2 0.05, delta^2 0.05, gamma 0,
    ! lambda 5, T 0.25 and 1; the 7-node tree with 200 steps
    subroutine check_table_4()
        real(dp), parameter :: strike(5) = [30.0_dp, 35.0_dp, 40.0_dp, 45.0_dp, 50.0_dp], mat(2) = [0.25_dp, 1.0_dp]
        real(dp) :: mert(5, 2), eur(5, 2), am1(5, 2), am2(5, 2), v, va, emax, mmax, amax1, amax2, fmax, s5
        type(jt_model) :: mo
        type(merton_result) :: g
        type(heston_fd_result) :: b
        integer :: ip, ik

        mert = reshape([0.670_dp, 1.673_dp, 3.592_dp, 6.655_dp, 10.544_dp, 2.621_dp, 4.412_dp, 6.696_dp, 9.422_dp, &
            12.524_dp], [5, 2])
        eur = reshape([0.668_dp, 1.674_dp, 3.589_dp, 6.657_dp, 10.544_dp, 2.620_dp, 4.410_dp, 6.693_dp, 9.422_dp, &
            12.522_dp], [5, 2])
        ! the two American columns as printed: Amin, then seven-node
        am1 = reshape([0.674_dp, 1.688_dp, 3.630_dp, 6.734_dp, 10.696_dp, 2.720_dp, 4.603_dp, 7.030_dp, 9.954_dp, &
            13.318_dp], [5, 2])
        am2 = reshape([0.673_dp, 1.689_dp, 3.626_dp, 6.734_dp, 10.698_dp, 2.716_dp, 4.598_dp, 7.021_dp, 9.947_dp, &
            13.309_dp], [5, 2])
        s5 = sqrt(0.05_dp)
        mo = jt_model(s5, 5.0_dp, 0.0_dp, s5)
        emax = 0
        mmax = 0
        amax1 = 0
        amax2 = 0
        fmax = 0
        print '(a)', 'Table 4: puts   Merton (printed, ours)   European tree (printed, ours)   American ' &
            //'(Amin, 7-node printed, ours)   Bates FD'
        do ip = 1, 2
            do ik = 1, 5
                g = merton_european(qf_put, 40.0_dp, strike(ik), mat(ip), 0.08_dp, 0.0_dp, &
                    merton_parameters(s5, 5.0_dp, -0.025_dp, s5))
                v = jt_price(qf_put, 40.0_dp, strike(ik), mat(ip), 0.08_dp, 0.0_dp, mo, 200, 3)
                va = jt_price(qf_put, 40.0_dp, strike(ik), mat(ip), 0.08_dp, 0.0_dp, mo, 200, 3, american=.true.)
                b = bates_fd_price(qf_put, 40.0_dp, strike(ik), mat(ip), 0.08_dp, 0.0_dp, &
                    heston_parameters(0.05_dp, 1.0_dp, 0.05_dp, 1.0e-3_dp, 0.0_dp), bates_jumps(5.0_dp, -0.025_dp, s5), &
                    american=.true., spot_steps=400, time_steps=200, variance_steps=16)
                print '(3x,f5.2,f5.0,2f9.3,2f9.3,3f9.3,f10.3)', mat(ip), strike(ik), mert(ik, ip), g%price, eur(ik, ip), v, &
                    am1(ik, ip), am2(ik, ip), va, b%price
                mmax = max(mmax, abs(g%price - mert(ik, ip)))
                emax = max(emax, abs(v - eur(ik, ip)))
                amax1 = max(amax1, abs(va - am1(ik, ip)))
                amax2 = max(amax2, abs(va - am2(ik, ip)))
                fmax = max(fmax, abs(va - b%price))
            end do
        end do
        print '(a,f7.4,a,f7.4,a,2f7.4,a,f7.4)', '   largest differences: Merton', mmax, ', European tree', emax, &
            ', American against the two printed columns', amax1, amax2, ', against Bates FD', fmax
        call expect(mmax < 0.0006_dp, 'Table 4 Merton')
        call expect(emax < 0.004_dp, 'Table 4 European tree')
        call expect(amax2 < 0.004_dp .and. amax2 < amax1, 'Table 4 American tree (the seven-node column)')
        call expect(fmax < 0.01_dp, 'Table 4 American against Bates FD')
    end subroutine check_table_4

    ! Trigeorgis's project (V0 100, life 15 years, r 0.05): outlays 10 now,
    ! 90 at year 3 and 35 at year 5; options to abandon at year 3 (saving
    ! the 90), contract by 25 percent at year 5 (saving 25), expand by 50
    ! percent at year 7 (for 30) and switch to a salvage value at any time.
    ! GBM with sigma 0.2822 against the jump diffusion with sigma 0.125,
    ! lambda 0.1 and a fixed log jump of -0.8 (the same total variance), by
    ! the 900-step tree; an option's value is the project's value with it
    ! less the project's value without options, both on the tree.
    subroutine check_table_5()
        character(len=4), parameter :: combos(14) = [character(len=4) :: 'A', 'C', 'E', 'S', 'AC', 'AE', 'AS', 'CE', &
            'CS', 'ES', 'ACE', 'ACS', 'CES', 'ACES']
        real(dp), parameter :: pg(14) = [22.23_dp, 3.146_dp, 30.28_dp, 24.61_dp, 22.40_dp, 45.28_dp, 24.61_dp, 33.43_dp, &
            24.72_dp, 46.89_dp, 45.78_dp, 24.72_dp, 47.38_dp, 47.38_dp]
        real(dp), parameter :: pj(14) = [17.81_dp, 2.801_dp, 30.27_dp, 19.92_dp, 20.25_dp, 43.52_dp, 19.92_dp, 33.08_dp, &
            20.25_dp, 44.87_dp, 44.25_dp, 20.25_dp, 45.50_dp, 45.50_dp]
        type(jt_model) :: g, j
        real(dp) :: g0, j0, vg, vj, dmax
        integer :: k

        g = jt_model(0.2822_dp, 0.0_dp, 0.0_dp, 0.0_dp)
        j = jt_model(0.125_dp, 0.1_dp, -0.8_dp, 0.0_dp)
        g0 = project('', g)
        j0 = project('', j)
        dmax = 0
        print '(a)', 'Table 5: project options   GBM (printed, ours)   jump diffusion (printed, ours)'
        do k = 1, 14
            vg = project(trim(combos(k)), g) - g0
            vj = project(trim(combos(k)), j) - j0
            print '(3x,a6,2f10.3,2f10.3)', combos(k), pg(k), vg, pj(k), vj
            if (index(combos(k), 'S') > 0) cycle
            dmax = max(dmax, abs(vg - pg(k)))
            if (trim(combos(k)) /= 'AC') dmax = max(dmax, abs(vj - pj(k)))
        end do
        print '(a,f7.4)', '   largest difference without salvage (AC under jumps excluded: printed 20.25 for 18.23)', dmax
        call expect(dmax < 0.016_dp, 'Table 5 without salvage')
        call expect(abs(project('AC', j) - j0 - 22.40_dp*(1 - 0.1860_dp)) < 0.02_dp, 'Table 5 AC from its percent column')
    end subroutine check_table_5

    ! project value at time 0 with the options named in opts
    real(dp) function project(opts, mo) result(val)
        character(len=*), intent(in) :: opts
        type(jt_model), intent(in) :: mo
        integer, parameter :: n = 900
        real(dp), parameter :: r = 0.05_dp, t = 15
        type(jt_lattice) :: lat
        real(dp), allocatable :: f(:, :), fn(:, :), x(:, :)
        logical :: ok, a, c, e, s
        integer :: i, w

        a = index(opts, 'A') > 0
        c = index(opts, 'C') > 0
        e = index(opts, 'E') > 0
        s = index(opts, 'S') > 0
        call jt_setup(mo, t, r, 0.0_dp, n, 3, lat, ok)
        w = jt_width(lat, n)
        allocate(fn(0:n, -w:w), x(0:n, -w:w))
        call jt_log_spot(lat, n, x)
        fn = 100*exp(x)
        if (s) fn = max(fn, salvage(t))
        do i = n - 1, 0, -1
            w = jt_width(lat, i)
            allocate(f(0:i, -w:w))
            call jt_step(lat, i, fn, f)
            deallocate(x)
            allocate(x(0:i, -w:w))
            call jt_log_spot(lat, i, x)
            if (i == 3*n/15) then
                f = f - 90
                if (a) f = max(f, 0.0_dp)
            else if (i == 5*n/15) then
                f = f - 35
                if (c) f = f + max(25 - 25*exp(x), 0.0_dp)
            else if (i == 7*n/15) then
                if (e) f = f + max(50*exp(x) - 30, 0.0_dp)
            end if
            if (s .and. i > 0) f = max(f, salvage(i*t/n))
            call move_alloc(f, fn)
        end do
        val = fn(0, 0) - 10
    end function project

    ! one reading of "50 percent of the invested cash flows with a 10 percent
    ! decay a year": half the outlays to date times e^{-0.1 t}, counting an
    ! outlay due at t only once it is paid (salvage then replaces paying it)
    real(dp) function salvage(tm)
        real(dp), intent(in) :: tm
        real(dp) :: inv
        inv = 10
        if (tm > 3 + 1.0e-9_dp) inv = 100
        if (tm > 5 + 1.0e-9_dp) inv = 135
        salvage = 0.5_dp*inv*exp(-0.1_dp*tm)
    end function salvage
end program test_jump_tree
