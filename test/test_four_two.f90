program test_four_two
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future
    use qf_three_halves, only: three_halves_parameters, three_halves_cf, three_halves_result, &
        three_halves_price_strip, three_halves_vix_future_result, three_halves_vix_future, &
        three_halves_vix_option_result, three_halves_vix_option_strip
    use qf_four_two, only: four_two_parameters, four_two_result, four_two_valid, four_two_cf, four_two_price, &
        four_two_price_strip, four_two_vix_squared, four_two_vix_future_result, four_two_vix_future, &
        four_two_vix_option_result, four_two_vix_option_strip, four_two_vix_option, four_two_from_three_halves
    implicit none
    ! Model A: VIX floor 2 sqrt(a b) = 40 points, above every listed strike.
    type(four_two_parameters), parameter :: ma = four_two_parameters(0.04_dp, 2.0_dp, 0.05_dp, 0.25_dp, -0.7_dp, &
        0.8_dp, 0.05_dp)
    ! Model L: floor about 10 points, so VIX crosses most strikes twice.
    type(four_two_parameters), parameter :: ml = four_two_parameters(0.03_dp, 3.0_dp, 0.04_dp, 0.3_dp, -0.8_dp, &
        0.9_dp, 0.003_dp)
    real(dp), parameter :: vk(6) = [10.0_dp, 14.0_dp, 18.0_dp, 22.0_dp, 30.0_dp, 45.0_dp]
    type(four_two_parameters) :: m
    type(heston_parameters) :: hm
    type(three_halves_parameters) :: tm
    type(four_two_result) :: spx(3), pair(2)
    type(heston_result) :: hr(3)
    type(three_halves_result) :: tr(3)
    type(four_two_vix_future_result) :: fut
    type(heston_vix_future_result) :: hfut
    type(three_halves_vix_future_result) :: tfut
    type(four_two_vix_option_result) :: calls(6), puts(6), one
    type(three_halves_vix_option_result) :: tcalls(6)
    complex(dp) :: phi, psi
    real(dp) :: err, err2, df
    integer :: status, status2, ev, i
    integer, parameter :: sides(3) = [qf_call, qf_call, qf_call]

    ! Validity.
    if (.not. four_two_valid(ma) .or. .not. four_two_valid(ml)) error stop 'valid models'
    m = ma
    m%sigma = 0.6_dp                             ! 2 kappa theta = 0.2 < sigma^2 = 0.36 with b > 0
    if (four_two_valid(m)) error stop 'Feller with b > 0'
    m%b = 0                                      ! Heston needs no Feller condition
    if (.not. four_two_valid(m)) error stop 'Heston limit valid'
    m = ma
    m%a = 0
    m%b = 0
    if (four_two_valid(m)) error stop 'a = b = 0'
    m = ma
    m%rho = 1.5_dp
    if (four_two_valid(m)) error stop 'rho'

    ! Characteristic function of ln(S_T/F) against mpmath (hyp1f1, 30 digits).
    call check_cf(ma, 0.5_dp, (3.0_dp, -0.5_dp), (0.6634868570819327_dp, -0.018600728659144524_dp))
    call check_cf(ma, 0.5_dp, (12.0_dp, 0.0_dp), (0.0022552248444083285_dp, -0.004172765677899284_dp))
    call check_cf(four_two_parameters(0.09071996801767533_dp, 7.818454037277686_dp, 0.03719991706743077_dp, &
        0.4410194181130678_dp, 0.049078363298452166_dp, 0.13547160840107259_dp, 0.17536035208162126_dp), &
        0.011447698201546553_dp, (48.30440160269798_dp, -0.5_dp), &
        (0.005119066153574882_dp, 0.00028476551950726325_dp))
    ! Near the Feller boundary: the Kummer parameters a + 1 and c are small and complex.
    call check_cf(four_two_parameters(0.08964809143799089_dp, 2.1368079187690507_dp, 0.06843584819139642_dp, &
        0.5134889196279099_dp, -0.6194747535661018_dp, 1.7425332713875714_dp, 0.0016763041707931017_dp), &
        0.2635708723072313_dp, (19.645568774722005_dp, -0.5_dp), &
        (-0.003010957439396458_dp, -0.0020077578298275368_dp))
    ! phi(-i) = 1, here with c = 0.037: the integrand's end singularity needs the stretched map.
    call check_cf(four_two_parameters(0.02343005355405252_dp, 2.431508477237218_dp, 0.06018267314611413_dp, &
        0.530102508379566_dp, -0.811596953133327_dp, 0.14586294985597706_dp, 0.001591221826863524_dp), &
        0.7380740992734272_dp, (0.0_dp, -1.0_dp), (1.0_dp, 0.0_dp))
    call four_two_cf((0.0_dp, -1.0_dp), ma, 2.0_dp, phi, err, status)
    if (status /= qf_ok .or. abs(phi - 1) > 1.0e-13_dp) error stop 'martingale'
    ! sigma 1e-3 below the martingale cap rho b + sqrt((rho b)^2 + 2 kappa theta), where
    ! c ~ 0.004 needs an end stretch q ~ 250 (capped at 50 before).
    m = four_two_parameters(8.54221e-2_dp, 3.00441_dp, 6.81996e-2_dp, 0.6375784172498544_dp, -0.99_dp, &
        7.40862e-1_dp, 1.96147e-3_dp)
    call check_cf(m, 0.25_dp, (0.01_dp, -0.5_dp), (0.9984817135729104_dp, -2.904118456722997e-07_dp))
    call check_cf(m, 0.25_dp, (3.0_dp, -0.5_dp), (0.9489709305060678_dp, 0.005598943160987083_dp))
    call check_cf(m, 0.25_dp, (40.0_dp, -0.5_dp), (-0.07933501436823509_dp, -0.03884712242096276_dp))
    call four_two_price_strip(sides, 5000.0_dp, [4500.0_dp, 5000.0_dp, 5500.0_dp], 0.5_dp, 0.04_dp, 0.012_dp, m, spx, ev)
    if (any(spx%status /= qf_ok)) error stop 'SPX strip near the martingale cap'

    ! a = 0 is the 3/2 model for 1/v: v0' = b^2/v0, kappa' = (kappa theta - sigma^2)/b^2,
    ! theta' = kappa/kappa', epsilon = sigma/b, rho' = -rho.
    m = four_two_parameters(25.0_dp, 4.0_dp, 20.0_dp, 3.0_dp, -0.6_dp, 0.0_dp, 1.0_dp)
    tm = three_halves_parameters(1/m%v0, (m%kappa*m%theta - m%sigma**2), m%kappa/(m%kappa*m%theta - m%sigma**2), &
        m%sigma, -m%rho)
    m = four_two_from_three_halves(tm, 1.0_dp)
    if (maxval(abs([m%v0, m%kappa, m%theta, m%sigma, m%rho, m%a, m%b] - [25.0_dp, 4.0_dp, 20.0_dp, 3.0_dp, &
        -0.6_dp, 0.0_dp, 1.0_dp])) > 1.0e-12_dp) error stop 'from three halves'
    call four_two_cf((7.0_dp, -0.5_dp), m, 0.5_dp, phi, err, status)
    call three_halves_cf((7.0_dp, -0.5_dp), tm, 0.5_dp, psi, err2, status2)
    if (status /= qf_ok .or. status2 /= qf_ok .or. abs(phi - psi) > 1.0e-13_dp) error stop 'a = 0 CF'
    call four_two_price_strip(sides, 100.0_dp, [80.0_dp, 100.0_dp, 120.0_dp], 0.5_dp, 0.0_dp, 0.0_dp, m, spx, ev)
    call three_halves_price_strip(sides, 100.0_dp, [80.0_dp, 100.0_dp, 120.0_dp], 0.5_dp, 0.0_dp, 0.0_dp, tm, tr, ev)
    if (any(spx%status /= qf_ok) .or. maxval(abs(spx%price - tr%price)) > 1.0e-9_dp) error stop 'a = 0 prices'

    ! b = 0 is Heston on a^2 v.
    m = ma
    m%b = 0
    hm = heston_parameters(m%a**2*m%v0, m%kappa, m%a**2*m%theta, m%a*m%sigma, m%rho)
    call four_two_price_strip(sides, 100.0_dp, [80.0_dp, 100.0_dp, 120.0_dp], 0.5_dp, 0.03_dp, 0.01_dp, m, spx, ev)
    hr = heston_price(sides, 100.0_dp, [80.0_dp, 100.0_dp, 120.0_dp], 0.5_dp, 0.03_dp, 0.01_dp, hm)
    if (any(spx%status /= qf_ok) .or. maxval(abs(spx%price - hr%price)) > 1.0e-9_dp) error stop 'b = 0 prices'

    ! SPX calls against the Lewis integral in mpmath (F = 100, no discounting).
    call four_two_price_strip(sides, 100.0_dp, [80.0_dp, 100.0_dp, 120.0_dp], 0.5_dp, 0.0_dp, 0.0_dp, ma, spx, ev)
    if (any(spx%status /= qf_ok)) error stop 'SPX status'
    if (maxval(abs(spx%price - [23.326752940793179145_dp, 11.843961133766608387_dp, &
        5.6303903357505781699_dp])) > 1.0e-10_dp) error stop 'SPX prices'
    ! Put-call parity with carry, and scalar against strip.
    call four_two_price_strip([qf_call, qf_put], 5000.0_dp, [4600.0_dp, 4600.0_dp], 0.25_dp, 0.04_dp, 0.012_dp, &
        ml, pair, ev)
    if (any(pair%status /= qf_ok)) error stop 'parity status'
    if (abs(pair(1)%price - pair(2)%price - exp(-0.04_dp*0.25_dp)*(5000*exp(0.028_dp*0.25_dp) - 4600)) &
        > 1.0e-9_dp*5000) error stop 'SPX parity'
    pair(1) = four_two_price(qf_put, 5000.0_dp, 4600.0_dp, 0.25_dp, 0.04_dp, 0.012_dp, ml)
    if (abs(pair(1)%price - pair(2)%price) > 1.0e-9_dp*5000) error stop 'scalar versus strip'

    ! VIX^2(v) against SciPy: U-shaped in v, minimum near 4 a b = 0.16 (1600 points^2).
    if (abs(four_two_vix_squared(ma, 0.04_dp)/1712.11907856360153_dp - 1) > 1.0e-12_dp) error stop 'VIX^2'
    if (abs(four_two_vix_squared(ma, 0.002_dp)/7644.42783437599792_dp - 1) > 1.0e-12_dp) error stop 'VIX^2 low v'
    if (abs(four_two_vix_squared(ma, 0.5_dp)/3829.90465103523002_dp - 1) > 1.0e-12_dp) error stop 'VIX^2 high v'

    ! VIX future against SciPy.
    fut = four_two_vix_future(ma, 0.1_dp)
    if (fut%status /= qf_ok .or. abs(fut%price/42.09001539918946_dp - 1) > 1.0e-12_dp) error stop 'VIX future'
    if (.not. (fut%vix_variance > 0)) error stop 'VIX variance'

    ! Model A: strikes up to 30 are below the floor, so calls are forwards and puts are
    ! worthless; 45 is above it, a true option (parity).
    call four_two_vix_option_strip([(qf_call, i = 1, 6)], ma, vk, 0.1_dp, 0.03_dp, calls)
    call four_two_vix_option_strip([(qf_put, i = 1, 6)], ma, vk, 0.1_dp, 0.03_dp, puts)
    if (any(calls%status /= qf_ok) .or. any(puts%status /= qf_ok)) error stop 'floor status'
    if (any(puts(1:5)%price /= 0) .or. maxval(abs(calls(1:5)%price - exp(-0.003_dp)*(fut%price - vk(1:5)))) &
        > 1.0e-10_dp) error stop 'floor prices'
    if (.not. (puts(6)%price > 0) .or. abs(calls(6)%price - puts(6)%price - exp(-0.003_dp)*(fut%price - vk(6))) &
        > 1.0e-10_dp) error stop 'above the floor'

    ! Model L: two crossings. Futures and options against SciPy (ncx2 law, adaptive quad,
    ! crossings by brentq).
    fut = four_two_vix_future(ml, 0.2_dp)
    if (fut%status /= qf_ok .or. abs(fut%price/18.184504291415248_dp - 1) > 1.0e-11_dp) error stop 'VIX future, model L'
    call four_two_vix_option_strip([(qf_call, i = 1, 6)], ml, vk, 0.2_dp, 0.03_dp, calls)
    call four_two_vix_option_strip([(qf_put, i = 1, 6)], ml, vk, 0.2_dp, 0.03_dp, puts)
    if (any(calls%status /= qf_ok) .or. any(puts%status /= qf_ok)) error stop 'VIX option status'
    if (maxval(abs(calls%price - [8.135544292543281_dp, 4.2634269687724045_dp, &
        1.459318513584252_dp, 0.2905697591102886_dp, 0.0018412857826448183_dp, 1.321684675399218e-10_dp])) > 1.0e-9_dp) error stop 'VIX calls'
    if (maxval(abs(puts%price - [0.0_dp, 0.10395453244486517_dp, &
        1.275917933472454_dp, 4.083241035214231_dp, 11.74665627431807_dp, 26.65508444947662_dp])) > 1.0e-9_dp) error stop 'VIX puts'
    df = exp(-0.03_dp*0.2_dp)
    if (maxval(abs(calls%price - puts%price - df*(fut%price - vk))) > 1.0e-10_dp) error stop 'VIX parity'
    one = four_two_vix_option(qf_put, ml, 22.0_dp, 0.2_dp, 0.03_dp)
    if (one%status /= qf_ok .or. abs(one%price - puts(4)%price) > 1.0e-12_dp) error stop 'scalar VIX option'

    ! Near Feller (sigma^2/(2 kappa theta) = 0.95, shape 2 kappa theta/sigma^2 ~ 1): the law
    ! of v_T has mass near 0, so the VIX table must reach far below 1e-4 of the mean.
    m = four_two_parameters(8.54221e-2_dp, 3.00441_dp, 6.81996e-2_dp, 0.0_dp, -0.99_dp, 7.40862e-1_dp, 1.96147e-3_dp)
    m%sigma = sqrt(0.95_dp*2*m%kappa*m%theta)
    call four_two_vix_option_strip([(qf_call, i = 1, 6)], m, vk + 2, 0.13_dp, 0.04_dp, calls)
    call four_two_vix_option_strip([(qf_put, i = 1, 6)], m, vk + 2, 0.13_dp, 0.04_dp, puts)
    if (any(calls%status /= qf_ok) .or. any(puts%status /= qf_ok)) error stop 'near-Feller VIX status'
    if (maxval(abs(calls%price - puts%price - exp(-0.04_dp*0.13_dp)*(calls%futures - vk - 2))) > 1.0e-12_dp) &
        error stop 'near-Feller VIX parity'

    ! a = 0 VIX futures and options match 3/2.
    m = four_two_parameters(25.0_dp, 4.0_dp, 20.0_dp, 3.0_dp, -0.6_dp, 0.0_dp, 1.0_dp)
    fut = four_two_vix_future(m, 0.1_dp)
    tfut = three_halves_vix_future(tm, 0.1_dp)
    if (fut%status /= qf_ok .or. abs(fut%price/tfut%price - 1) > 1.0e-12_dp) error stop 'a = 0 VIX future'
    call four_two_vix_option_strip([(qf_call, i = 1, 6)], m, vk, 0.1_dp, 0.03_dp, calls)
    call three_halves_vix_option_strip([(qf_call, i = 1, 6)], tm, vk, 0.1_dp, 0.03_dp, tcalls)
    if (any(calls%status /= qf_ok) .or. maxval(abs(calls%price - tcalls%price)) > 1.0e-9_dp) &
        error stop 'a = 0 VIX options'
    ! b = 0 VIX future is the Heston one.
    m = ma
    m%b = 0
    fut = four_two_vix_future(m, 0.1_dp)
    hfut = heston_vix_future(heston_parameters(m%a**2*m%v0, m%kappa, m%a**2*m%theta, m%a*m%sigma, m%rho), 0.1_dp)
    if (fut%status /= qf_ok .or. abs(fut%price - hfut%price) > 1.0e-10_dp) error stop 'b = 0 VIX future'

    ! Input checks.
    m = ma
    m%sigma = 0.6_dp
    call four_two_cf((1.0_dp, 0.0_dp), m, 0.5_dp, phi, err, status)
    if (status /= qf_invalid) error stop 'invalid CF'
    spx(1) = four_two_price(qf_call, 100.0_dp, 100.0_dp, -1.0_dp, 0.0_dp, 0.0_dp, ma)
    if (spx(1)%status /= qf_invalid) error stop 'negative maturity'
    fut = four_two_vix_future(m, 0.1_dp)
    if (fut%status /= qf_invalid) error stop 'invalid future'
    one = four_two_vix_option(qf_call, ma, -5.0_dp, 0.1_dp, 0.0_dp)
    if (one%status /= qf_invalid) error stop 'negative VIX strike'

    print '(a)', 'test_four_two passed'
contains
    subroutine check_cf(model, t, u, expected)
        type(four_two_parameters), intent(in) :: model
        real(dp), intent(in) :: t
        complex(dp), intent(in) :: u, expected
        complex(dp) :: value
        real(dp) :: e
        integer :: s

        call four_two_cf(u, model, t, value, e, s)
        if (s /= qf_ok .or. abs(value - expected) > 1.0e-12_dp) then
            print *, u, value, expected, s
            error stop 'CF against mpmath'
        end if
    end subroutine check_cf
end program test_four_two
