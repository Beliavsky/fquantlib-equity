program test_vix
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_quiet_nan, ieee_value
    use qf_equity, only: dp, black_price, qf_put, qf_call, qf_ok, qf_invalid, qf_outside_bounds
    use qf_vix, only: vix_term_result, vix_index_result, vix_term, vix_term_contributions, &
        vix_constant_maturity, vix_years, vix_term_30d
    implicit none
    type(vix_term_result) :: near, next, a, b
    type(vix_index_result) :: idx
    real(dp), allocatable :: k1(:), cb1(:), ca1(:), pb1(:), pa1(:), k2(:), cb2(:), ca2(:), pb2(:), pa2(:)
    real(dp), allocatable :: contrib(:), dk(:)
    real(dp) :: t1, t2, nan, f, d, t
    real(dp) :: ks(201), cb(201), ca(201), pb(201), pa(201)
    integer :: unit, cm_minutes, m1, m2, i

    nan = ieee_value(0.0_dp, ieee_quiet_nan)

    ! Cboe VIX white paper, Appendix 3-5: trade date 2022-09-27 10:45:15 ET.
    open(newunit=unit, file='fixtures/vix_cboe_example.txt', status='old', action='read')
    read(unit, *) cm_minutes
    call read_term(unit, m1, k1, cb1, ca1, pb1, pa1)
    call read_term(unit, m2, k2, cb2, ca2, pb2, pa2)
    close(unit)
    t1 = vix_years(real(m1, dp))
    t2 = vix_years(real(m2, dp))
    if (abs(t1 - 0.0656088_dp) > 5.0e-8_dp .or. abs(t2 - 0.0855289_dp) > 5.0e-8_dp) error stop 'time to expiry'
    if (abs(vix_years(real(cm_minutes, dp)) - vix_term_30d) > 0) error stop '30-day term'
    if (vix_years(34484.99_dp) /= t1) error stop 'minutes round down'

    allocate(contrib(size(k1)), dk(size(k1)))
    call vix_term_contributions(t1, 0.00031664_dp, k1, cb1, ca1, pb1, pa1, contrib, dk, near)
    next = vix_term(t2, 0.00028797_dp, k2, cb2, ca2, pb2, pa2)
    if (near%status /= qf_ok .or. next%status /= qf_ok) error stop 'example status'
    if (near%atm_strike /= 1965 .or. next%atm_strike /= 1960) error stop 'ATM strikes'
    if (abs(near%forward - 1962.89996_dp) > 5.0e-6_dp) error stop 'near forward'
    if (abs(next%forward - 1962.40006_dp) > 5.0e-6_dp) error stop 'next forward'
    if (near%k0 /= 1960 .or. next%k0 /= 1960) error stop 'K0'
    if (abs(near%strip_sum - 0.0006320516_dp) > 5.0e-11_dp) error stop 'near contribution sum'
    if (abs(next%strip_sum - 0.0008314016_dp) > 5.0e-11_dp) error stop 'next contribution sum'
    if (abs(near%forward_correction - 0.00003337_dp) > 5.0e-9_dp) error stop 'near forward term'
    if (abs(next%forward_correction - 0.00001753_dp) > 5.0e-9_dp) error stop 'next forward term'
    if (abs(near%variance - 0.019233906_dp) > 5.0e-10_dp) error stop 'near variance'
    if (abs(next%variance - 0.019423884_dp) > 5.0e-10_dp) error stop 'next variance'
    idx = vix_constant_maturity(t1, near%variance, t2, next%variance, vix_term_30d)
    if (idx%status /= qf_ok .or. abs(idx%index - 13.927842_dp) > 5.0e-7_dp) error stop 'VIX 13.93'

    ! Published per-strike values (Appendix 3, 5) and the strike-selection tables.
    call expect(1370.0_dp, 5.0_dp, 0.0000005328_dp)
    call expect(1960.0_dp, 5.0_dp, 0.0000296432_dp)
    call expect(1965.0_dp, 5.0_dp, 0.0000272588_dp)
    call expect(2100.0_dp, 15.0_dp, 0.0000003401_dp)
    call expect(2125.0_dp, 25.0_dp, 0.0000005536_dp)
    call expect(1350.0_dp, 0.0_dp, 0.0_dp)   ! nonzero bid, but after two zero bids
    call expect(1365.0_dp, 0.0_dp, 0.0_dp)   ! zero bid
    call expect(2120.0_dp, 0.0_dp, 0.0_dp)   ! single zero bid skipped
    call expect(2225.0_dp, 0.0_dp, 0.0_dp)   ! nonzero bid, but after two zero bids
    if (count(contrib > 0) /= near%n_put + near%n_call + 1) error stop 'selected count'

    ! Flat lognormal smile on a wide, fine strip recovers sigma^2 to discretization error.
    t = 30.0_dp/365
    d = exp(-0.04_dp*t)
    f = 4000.0_dp
    ks = [(2000.0_dp + 20*i, i = 0, 200)]
    cb = black_price(qf_call, f, ks, d, 0.25_dp*sqrt(t))
    pb = black_price(qf_put, f, ks, d, 0.25_dp*sqrt(t))
    ca = cb
    pa = pb
    a = vix_term(t, 0.04_dp, ks, cb, ca, pb, pa)
    if (a%status /= qf_ok .or. abs(a%forward - f) > 1.0e-9_dp*f) error stop 'parity forward'
    if (abs(a%index - 25.0_dp) > 0.02_dp) error stop 'flat smile'
    ! Tiny quotes far out are rounded to zero: wings truncate, variance falls.
    where (cb < 0.005_dp) cb = 0
    where (pb < 0.005_dp) pb = 0
    b = vix_term(t, 0.04_dp, ks, cb, cb + 0.01_dp, pb, pb + 0.01_dp)
    if (b%status /= qf_ok .or. b%n_put >= a%n_put .or. b%n_call >= a%n_call) error stop 'zero-bid truncation'

    ! Null quotes are removed, not counted as zero bids; ties go to the lowest strike.
    a = vix_term(t1, 0.0_dp, [90.0_dp, 95.0_dp, 100.0_dp, 105.0_dp, 110.0_dp], &
        [11.0_dp, 6.0_dp, 2.0_dp, 0.5_dp, 0.2_dp], [11.0_dp, 6.0_dp, 2.0_dp, 0.5_dp, 0.2_dp], &
        [0.2_dp, nan, 2.0_dp, 5.0_dp, 10.0_dp], [0.2_dp, nan, 2.0_dp, 5.0_dp, 10.0_dp])
    if (a%status /= qf_ok .or. a%n_put /= 1 .or. a%k0 /= 100) error stop 'null put skipped'
    a = vix_term(t1, 0.0_dp, [95.0_dp, 100.0_dp, 105.0_dp, 110.0_dp], [6.0_dp, 3.0_dp, 1.0_dp, 0.5_dp], &
        [6.0_dp, 3.0_dp, 1.0_dp, 0.5_dp], [1.0_dp, 2.0_dp, 2.0_dp, 9.0_dp], [1.0_dp, 2.0_dp, 2.0_dp, 9.0_dp])
    if (a%atm_strike /= 100 .or. abs(a%forward - 101) > 1.0e-12_dp) error stop 'ATM tie'

    ! Cannot be calculated: no OTM calls, crossed K0, bad inputs.
    a = vix_term(t1, 0.0_dp, [95.0_dp, 100.0_dp, 105.0_dp], [5.5_dp, 2.0_dp, 0.0_dp], [5.5_dp, 2.0_dp, 0.1_dp], &
        [0.5_dp, 2.0_dp, 5.5_dp], [0.5_dp, 2.0_dp, 5.5_dp])
    if (a%status /= qf_invalid .or. a%n_call /= 0 .or. .not. ieee_is_nan(a%variance)) error stop 'no calls'
    a = vix_term(t1, 0.0_dp, [95.0_dp, 100.0_dp, 105.0_dp], [5.5_dp, 2.1_dp, 0.5_dp], [5.5_dp, 2.0_dp, 0.5_dp], &
        [0.5_dp, 2.0_dp, 5.5_dp], [0.5_dp, 2.0_dp, 5.5_dp])
    if (a%status /= qf_invalid) error stop 'crossed K0'
    a = vix_term(t1, 0.0_dp, [95.0_dp, 100.0_dp, 100.0_dp], [5.5_dp, 2.0_dp, 2.0_dp], [5.5_dp, 2.0_dp, 2.0_dp], &
        [0.5_dp, 2.0_dp, 2.0_dp], [0.5_dp, 2.0_dp, 2.0_dp])
    if (a%status /= qf_invalid) error stop 'duplicate strike'
    a = vix_term(t1, 0.0_dp, [95.0_dp, 100.0_dp, 105.0_dp], [5.5_dp, 2.0_dp, 0.5_dp], [5.5_dp, 2.0_dp, 0.5_dp], &
        [-0.5_dp, 2.0_dp, 5.5_dp], [0.5_dp, 2.0_dp, 5.5_dp])
    if (a%status /= qf_invalid) error stop 'negative quote'

    ! Constant maturity: exact at a bracket end, scale-free in time, and signals negatives.
    idx = vix_constant_maturity(t1, 0.04_dp, t2, 0.09_dp, t1)
    if (abs(idx%variance - 0.04_dp) > 1.0e-15_dp) error stop 'near-end weight'
    idx = vix_constant_maturity(t1, 0.04_dp, t2, 0.09_dp, t2)
    if (abs(idx%variance - 0.09_dp) > 1.0e-15_dp) error stop 'next-end weight'
    idx = vix_constant_maturity(0.10_dp, 0.09_dp, 0.20_dp, 0.0_dp, 0.30_dp)
    if (idx%status /= qf_outside_bounds .or. .not. ieee_is_nan(idx%index)) error stop 'negative extrapolation'
    idx = vix_constant_maturity(t2, 0.04_dp, t1, 0.09_dp, vix_term_30d)
    if (idx%status /= qf_invalid) error stop 'term order'
contains
    subroutine read_term(u, minutes, k, cb, ca, pb, pa)
        integer, intent(in) :: u
        integer, intent(out) :: minutes
        real(dp), allocatable, intent(out) :: k(:), cb(:), ca(:), pb(:), pa(:)
        real(dp) :: rate
        integer :: n, j

        read(u, *) minutes, rate, n
        allocate(k(n), cb(n), ca(n), pb(n), pa(n))
        do j = 1, n
            read(u, *) k(j), cb(j), ca(j), pb(j), pa(j)
        end do
    end subroutine read_term

    subroutine expect(strike, delta, value)
        real(dp), intent(in) :: strike, delta, value
        integer :: j

        j = findloc(k1, strike, 1)
        if (j == 0) error stop 'strike missing from fixture'
        if (dk(j) /= delta .or. abs(contrib(j) - value) > 5.0e-11_dp) error stop 'per-strike contribution'
    end subroutine expect
end program test_vix
