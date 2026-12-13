program test_strike_coverage
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_surface, only: vol_outside_grid
    use qf_strike_coverage, only: strike_bracket,find_strike_bracket
    implicit none
    type(strike_bracket) :: b
    real(dp), parameter :: strikes(*) = [80._dp, 95._dp, 110._dp, 140._dp]
    b = find_strike_bracket(strikes,105._dp,log(100._dp/105))
    if (b%status /= qf_ok) error stop 'in-range bracket failed'
    if (b%lower /= 95 .or. b%upper /= 110 .or. b%width /= 15) error stop 'wrong bracket'
    if (abs(b%distance_down-5) > 1.e-11_dp .or. abs(b%distance_up-10) > 1.e-11_dp) error stop 'wrong distances'
    if (abs(b%width_over_forward-15._dp/105) > 1.e-12_dp) error stop 'wrong relative width'
    b = find_strike_bracket(strikes,105._dp,log(140._dp/105))
    if (b%status /= qf_ok .or. b%width /= 0 .or. b%lower /= 140) error stop 'endpoint snap failed'
    b = find_strike_bracket(strikes(:1),100._dp,log(.8_dp))
    if (b%status /= qf_ok .or. b%width /= 0) error stop 'single-knot query failed'
    b = find_strike_bracket(strikes,105._dp,huge(1._dp))
    if (b%status /= vol_outside_grid) error stop 'overflow guard failed'
    b = find_strike_bracket(strikes(4:1:-1),105._dp,0._dp)
    if (b%status /= qf_invalid) error stop 'unsorted input accepted'
    b = find_strike_bracket(strikes,0._dp,0._dp)
    if (b%status /= qf_invalid) error stop 'zero forward accepted'
    print '(a)','Strike coverage: bracket, distances, knots, scale and invalid inputs passed.'
end program test_strike_coverage
