program test_three_halves
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, iv_result
    use qf_vix, only: vix_term_30d
    use qf_vix_options, only: vix_option_implied_vol
    use qf_three_halves, only: three_halves_parameters, three_halves_result, three_halves_valid, &
        three_halves_cf, three_halves_price, three_halves_price_strip, complex_log_gamma, &
        three_halves_expected_variance, three_halves_vix_squared, three_halves_vix_future_result, &
        three_halves_vix_future, three_halves_vix_option_result, three_halves_vix_option_strip
    implicit none
    type(three_halves_parameters), parameter :: a = three_halves_parameters(0.04_dp, 20.0_dp, 0.05_dp, 6.0_dp, -0.8_dp)
    type(three_halves_parameters), parameter :: b = three_halves_parameters(0.04_dp, 5.0_dp, 0.05_dp, 2.0_dp, -0.95_dp)
    real(dp), parameter :: vk(5) = [12.0_dp, 18.0_dp, 22.0_dp, 30.0_dp, 45.0_dp]
    type(three_halves_result) :: spx(3), pair(2)
    type(three_halves_vix_future_result) :: fut
    type(three_halves_vix_option_result) :: calls(5), puts(5)
    type(iv_result) :: iv(5)
    complex(dp) :: phi, plus, minus
    real(dp) :: err, m1, m2, h
    integer :: status, ev, i

    ! log Gamma against SciPy (modulo 2 pi i).
    if (abs(exp(complex_log_gamma((0.5_dp, 3.0_dp)) - (-3.7934504504362225_dp, 0.3098192710864405_dp)) - 1) &
        > 1.0e-13_dp) error stop 'log gamma, small argument'
    if (abs(exp(complex_log_gamma((30.0_dp, 200.0_dp)) - (-156.8337173840801_dp, 903.8343648907934_dp)) - 1) &
        > 1.0e-12_dp) error stop 'log gamma, large argument'

    ! Characteristic function of ln(S_T/F) against mpmath (30 digits).
    call check_cf(a, 0.5_dp, (1.0_dp, 0.0_dp), (0.9896932688812448_dp, -0.009319607649631502_dp))
    call check_cf(a, 0.5_dp, (20.0_dp, -0.5_dp), (0.02508752733523737_dp, 0.07500975724253806_dp))
    call check_cf(a, 0.5_dp, (50.0_dp, 0.0_dp), (2.6324152538059343e-05_dp, 2.6062688219261184e-05_dp))
    call check_cf(b, 0.02_dp, (60.0_dp, -0.5_dp), (0.23755664592949388_dp, 0.015500047578978339_dp))
    call check_cf(b, 0.02_dp, (200.0_dp, 0.0_dp), (-1.1065479793086812e-07_dp, 1.5959536735210773e-07_dp))
    ! phi(-i) = 1: the forward is a martingale.
    call three_halves_cf((0.0_dp, -1.0_dp), a, 0.5_dp, phi, err, status)
    if (status /= qf_ok .or. abs(phi - 1) > 1.0e-13_dp) error stop 'martingale'

    ! SPX calls against the Lewis integral in mpmath (F = 100, no discounting).
    call three_halves_price_strip([qf_call, qf_call, qf_call], 100.0_dp, [80.0_dp, 100.0_dp, 120.0_dp], 0.5_dp, &
        0.0_dp, 0.0_dp, a, spx, ev)
    if (any(spx%status /= qf_ok)) error stop 'SPX status'
    if (maxval(abs(spx%price - [20.59938918071371671578_dp, 5.352203014264314684564_dp, &
        0.2832421562707598682799_dp])) > 1.0e-10_dp) error stop 'SPX prices'
    ! Put-call parity with carry.
    call three_halves_price_strip([qf_call, qf_put], 5000.0_dp, [4600.0_dp, 4600.0_dp], 0.25_dp, 0.04_dp, &
        0.012_dp, b, pair, ev)
    if (any(pair%status /= qf_ok)) error stop 'parity status'
    if (abs(pair(1)%price - pair(2)%price - exp(-0.04_dp*0.25_dp)*(5000*exp(0.028_dp*0.25_dp) - 4600)) &
        > 1.0e-9_dp*5000) error stop 'SPX parity'
    pair(1) = three_halves_price(qf_put, 5000.0_dp, 4600.0_dp, 0.25_dp, 0.04_dp, 0.012_dp, b)
    if (abs(pair(1)%price - pair(2)%price) > 1.0e-9_dp*5000) error stop 'scalar versus strip'

    ! E[v_s | v] and VIX^2(v) against mpmath.
    if (abs(three_halves_expected_variance(a, 0.3_dp, 0.05_dp)/0.22460652686126328468_dp - 1) > 1.0e-13_dp) &
        error stop 'expected variance'
    if (abs(three_halves_expected_variance(a, 2.0_dp, 0.001_dp)/1.9222125968206423102_dp - 1) > 1.0e-13_dp) &
        error stop 'expected variance, short horizon'
    if (abs(three_halves_vix_squared(a, 0.04_dp)/402.68111349116231809_dp - 1) > 1.0e-12_dp) error stop 'VIX^2'
    if (abs(three_halves_vix_squared(a, 3.0_dp)/8212.8549620668286853_dp - 1) > 1.0e-12_dp) error stop 'VIX^2 high v'

    ! VIX futures and options against SciPy (ncx2 law, adaptive quad).
    fut = three_halves_vix_future(a, 0.1_dp)
    if (fut%status /= qf_ok .or. abs(fut%price - 19.823550696702544_dp) > 1.0e-10_dp) error stop 'VIX future'
    if (.not. (fut%vix_variance > 0)) error stop 'Jensen'
    call three_halves_vix_option_strip([(qf_call, i = 1, 5)], a, vk, 0.1_dp, 0.0_dp, calls)
    call three_halves_vix_option_strip([(qf_put, i = 1, 5)], a, vk, 0.1_dp, 0.0_dp, puts)
    if (any(calls%status /= qf_ok) .or. any(puts%status /= qf_ok)) error stop 'VIX option status'
    if (maxval(abs(calls%price - [7.823594035090352_dp, 2.3502294192638127_dp, 0.6458202469635979_dp, &
        0.03762065614253663_dp, 0.00038457109906680267_dp])) > 1.0e-10_dp) error stop 'VIX calls'
    if (maxval(abs(puts%price - [4.333838772374839e-05_dp, 0.5266787225612403_dp, 2.8222695502611277_dp, &
        10.214069959440073_dp, 25.176833874396607_dp])) > 1.0e-10_dp) error stop 'VIX puts'
    if (maxval(abs(calls%price - puts%price - (fut%price - vk))) > 1.0e-11_dp) error stop 'VIX parity'
    ! The 3/2 VIX smile slopes up (Heston's slopes down).
    iv = vix_option_implied_vol(qf_call, calls%futures, vk, 0.1_dp, 0.0_dp, calls%price)
    if (any(iv(2:)%vol <= iv(:4)%vol)) error stop 'upward VIX smile'
    call three_halves_vix_option_strip([(qf_call, i = 1, 5)], b, vk, 0.25_dp, 0.0_dp, calls)
    if (maxval(abs(calls%price - [8.033042010339987_dp, 2.136017229123908_dp, 0.2005718472942902_dp, &
        0.0001830840883834153_dp, 1.5636810014383306e-09_dp])) > 1.0e-10_dp) error stop 'VIX calls, case b'

    ! Without jumps E[VIX_T^2] = 1e4/tau E[int_T^{T+tau} v ds] = -2e4/tau (m(T+tau) - m(T)),
    ! m(t) = E[ln(S_t/F_t)] = Im phi'(0): the SPX characteristic function (Kummer)
    ! and the CIR expectation of 1/X must agree.
    h = 1.0e-3_dp
    m1 = mean_log(0.1_dp)
    m2 = mean_log(0.1_dp + vix_term_30d)
    if (abs(-2.0e4_dp*(m2 - m1)/vix_term_30d/fut%expected_square - 1) > 1.0e-8_dp) &
        error stop 'E[VIX^2] against the SPX characteristic function'

    ! Input checks.
    if (three_halves_valid(three_halves_parameters(0.04_dp, 0.1_dp, 0.05_dp, 1.0_dp, 1.0_dp))) &
        error stop 'martingale condition'
    call three_halves_cf((1.0_dp, 0.0_dp), three_halves_parameters(-0.04_dp, 1.0_dp, 0.05_dp, 1.0_dp, 0.0_dp), &
        1.0_dp, phi, err, status)
    if (status /= qf_invalid) error stop 'negative v0'
    call three_halves_price_strip([qf_call], 100.0_dp, [100.0_dp], 1.0_dp, 0.0_dp, 0.0_dp, a, spx(:1), ev, &
        tolerance=0.0_dp)
    if (spx(1)%status /= qf_invalid) error stop 'tolerance'
contains
    subroutine check_cf(model, t, u, expected)
        type(three_halves_parameters), intent(in) :: model
        real(dp), intent(in) :: t
        complex(dp), intent(in) :: u, expected
        complex(dp) :: value
        real(dp) :: e
        integer :: st

        call three_halves_cf(u, model, t, value, e, st)
        if (st /= qf_ok .or. abs(value - expected) > 1.0e-12_dp) error stop 'characteristic function'
    end subroutine check_cf

    ! E[ln(S_t/F_t)] by Richardson-extrapolated central differences of phi at 0.
    real(dp) function mean_log(t)
        real(dp), intent(in) :: t
        real(dp) :: d1, d2
        integer :: st

        call three_halves_cf(cmplx(h, 0.0_dp, dp), a, t, plus, err, st)
        call three_halves_cf(cmplx(-h, 0.0_dp, dp), a, t, minus, err, st)
        d1 = aimag(plus - minus)/(2*h)
        call three_halves_cf(cmplx(2*h, 0.0_dp, dp), a, t, plus, err, st)
        call three_halves_cf(cmplx(-2*h, 0.0_dp, dp), a, t, minus, err, st)
        d2 = aimag(plus - minus)/(4*h)
        mean_log = (4*d1 - d2)/3
    end function mean_log
end program test_three_halves
