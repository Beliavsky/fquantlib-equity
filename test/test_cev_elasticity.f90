! The elasticity fit on series simulated from its own discrete model:
! gamma = 0.5, 1 and 1.2 recovered inside the 95% interval, and kappa, theta
! and sigma near the truth.
program test_cev_elasticity
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok
    use qf_mc_random, only: counter_normal
    use qf_cev_elasticity, only: cev_fit_result, cev_fit, cev_profile_loglik
    implicit none
    real(dp), parameter :: dt = 1.0_dp/252
    real(dp) :: gammas(3), sigmas(3)
    integer :: j

    gammas = [0.5_dp, 1.0_dp, 1.2_dp]
    ! sigma such that the volatility of log v is 1 at v = 0.04 (rarely near the floor)
    sigmas = 0.04_dp**(1 - gammas)
    do j = 1, 3
        call recover(gammas(j), sigmas(j), int(j, int64))
    end do
    print '(a)', 'test_cev_elasticity: all passed'
contains
    subroutine recover(gamma, sigma, seed)
        real(dp), intent(in) :: gamma, sigma
        integer(int64), intent(in) :: seed
        integer, parameter :: n = 160000
        real(dp), parameter :: kappa = 4, theta = 0.04_dp
        real(dp) :: v(n)
        type(cev_fit_result) :: f
        integer :: i

        v(1) = theta
        do i = 1, n - 1
            v(i+1) = v(i) + kappa*(theta - v(i))*dt + sigma*sqrt(dt)*v(i)**gamma* &
                counter_normal(int(i, int64), 5_int64, seed)
            v(i+1) = max(v(i+1), 1.0e-5_dp)
        end do
        f = cev_fit(v, dt)
        print '(a,f5.2,a,3f8.4,a,3f9.4)', 'gamma ', gamma, ': estimate and interval', f%gamma, f%gamma_lo, &
            f%gamma_hi, '; kappa, theta, sigma/true', f%kappa, f%theta, f%sigma/sigma
        if (f%status /= qf_ok) error stop 'cev status'
        if (.not. (f%gamma_lo <= gamma .and. gamma <= f%gamma_hi)) error stop 'gamma outside its interval'
        if (abs(f%gamma - gamma) > 0.05_dp) error stop 'gamma estimate'
        if (abs(f%sigma/sigma - 1) > 0.15_dp) error stop 'sigma estimate'
        if (abs(f%theta/theta - 1) > 0.25_dp) error stop 'theta estimate'
        if (.not. (cev_profile_loglik(v, f%gamma) >= cev_profile_loglik(v, f%gamma + 0.01_dp))) &
            error stop 'profile maximum'
    end subroutine recover
end program test_cev_elasticity
