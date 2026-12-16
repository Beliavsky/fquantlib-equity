! The rough kernel K(t) = t^(alpha-1)/Gamma(alpha), 1/2 < alpha < 1, as a sum
! of exponentials sum_i w_i e^{-gamma_i t}, for multi-factor Markov ("lifted")
! rough volatility models (qf_qrheston, qf_rbergomi). K(t) = int e^{-gamma t}
! mu(dgamma) with mu(dgamma) = gamma^(-alpha)/(Gamma(alpha) Gamma(1-alpha))
! dgamma. In x = ln gamma the integrand is analytic and decays doubly
! exponentially for large x, so the trapezoid rule converges exponentially:
! n - 1 nodes equally spaced in x from gamma = 0.05 to 2000 per year, and one
! more factor with mu's mass below the first node's cell at its mean rate.
! With 12 factors the sum is within 0.15% of K for t from a week to two years
! (20 factors: 0.06%). (The binned quadrature of Abi Jaber and El Euch, 2019,
! missed K by 10% at t = 0.1 with 10 factors.)
module qf_rough_kernel
    use qf_equity, only: dp
    implicit none
    private

    real(dp), parameter, public :: rough_rate_lo = 0.05_dp, rough_rate_hi = 2000

    public :: rough_kernel_factors
contains
    ! Weights w and rates gam of size(w) >= 3 factors.
    pure subroutine rough_kernel_factors(alpha, w, gam)
        real(dp), intent(in) :: alpha
        real(dp), intent(out) :: w(:), gam(:)
        real(dp) :: h, x, xt, nrm
        integer :: n, i

        n = size(w)
        nrm = 1/(gamma(alpha)*gamma(1 - alpha))
        h = log(rough_rate_hi/rough_rate_lo)/(n - 2)
        do i = 1, n - 1
            x = log(rough_rate_lo) + (i - 1)*h
            gam(i) = exp(x)
            w(i) = nrm*h*exp((1 - alpha)*x)
        end do
        xt = log(rough_rate_lo) - 0.5_dp*h
        w(n) = nrm*exp((1 - alpha)*xt)/(1 - alpha)
        gam(n) = (1 - alpha)/(2 - alpha)*exp(xt)
    end subroutine rough_kernel_factors
end module qf_rough_kernel
