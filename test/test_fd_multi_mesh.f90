program test_fd_multi_mesh
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_fd, only: fd_result,fd_bad_grid
    use qf_fd_mesh, only: multi_concentrated_log_grid
    use qf_fd_strip, only: finite_difference_strip,fd_trbdf2
    implicit none
    real(dp) :: a(0:128),b(0:128),exact(0:128),slo,shi
    real(dp), parameter :: strikes(4)=[88._dp,102._dp,111._dp,102._dp]
    integer, parameter :: sides(4)=[qf_put,qf_call,qf_call,qf_put]
    type(fd_result) :: first(4),second(4)
    logical :: ok
    integer :: i

    call multi_concentrated_log_grid(.8_dp,[.25_dp,-.37_dp,.1_dp],a,ok)
    if (.not. ok .or. a(0)/=-.8_dp .or. a(64)/=0 .or. a(128)/=.8_dp) error stop 'spot and boundaries'
    if (minval(a(1:)-a(:127))<.001_dp) error stop 'sliver interval'
    call multi_concentrated_log_grid(.8_dp,[0._dp,.1_dp,-.37_dp,.25_dp,.1_dp],b,ok)
    if (.not. ok .or. any(a/=b)) error stop 'order and duplicates'
    call multi_concentrated_log_grid(.8_dp,[.9_dp],a,ok)
    if (ok) error stop 'out of domain'
    call multi_concentrated_log_grid(.8_dp,[ieee_value(0._dp,ieee_quiet_nan)],a,ok)
    if (ok) error stop 'invalid center'

    ! With only the spot center the inverse density is exactly sinh.
    call multi_concentrated_log_grid(.8_dp,[real(dp)::],a,ok,pin_spot=.false.)
    if (.not. ok) error stop 'one center'
    slo=asinh(-10._dp)
    shi=asinh(10._dp)
    exact=[(.08_dp*sinh(slo+(shi-slo)*i/128),i=0,128)]
    if (maxval(abs(a-exact))>5.e-14_dp) error stop 'sinh inverse'
    first=finite_difference_strip(sides,100._dp,strikes,.2_dp,.04_dp,.01_dp,.25_dp,64,72,time_scheme=fd_trbdf2)
    second=finite_difference_strip(sides,100._dp,strikes,.2_dp,.04_dp,.01_dp,.25_dp,64,72,time_scheme=fd_trbdf2, &
        mesh_strikes=[real(dp)::])
    if (any(first%status/=qf_ok) .or. any(second%status/=qf_ok)) error stop 'valid baseline'
    if (any(first%price/=second%price) .or. any(first%gamma/=second%gamma)) error stop 'default changed'
    first=finite_difference_strip(sides,100._dp,strikes,.2_dp,.04_dp,.01_dp,.25_dp,64,72,time_scheme=fd_trbdf2, &
        mesh_strikes=[88._dp,102._dp,111._dp])
    second=finite_difference_strip(sides,100._dp,strikes,.2_dp,.04_dp,.01_dp,[.25_dp,.25_dp,.25_dp,.25_dp],64,72, &
        time_scheme=fd_trbdf2,mesh_strikes=[111._dp,88._dp,111._dp,102._dp])
    if (any(first%status/=qf_ok) .or. any(second%status/=qf_ok)) error stop 'valid multi'
    if (any(first%price/=second%price) .or. any(first%gamma/=second%gamma)) error stop 'invariance'
    first=finite_difference_strip(sides,100._dp,strikes,.2_dp,.04_dp,.01_dp,.25_dp,64,72,mesh_strikes=[1.e9_dp])
    if (any(first%status/=fd_bad_grid)) error stop 'outside strip domain'
    first=finite_difference_strip(sides,100._dp,strikes,.2_dp,.04_dp,.01_dp,.25_dp,64,72,mesh_strikes=[0._dp])
    if (any(first%status/=qf_invalid)) error stop 'bad strike'
end program test_fd_multi_mesh
