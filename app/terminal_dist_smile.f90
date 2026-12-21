! Implied volatility smiles when the terminal price, or its log, has a given
! distribution with a given mean and standard deviation: the experiment of
! vivek-v-rao/Non-lognormal-option-pricing (xquad_option.py), with closed-form
! prices from qf_terminal_dist instead of quadrature.
!
!   terminal_dist_smile [mean std [skew [kmin kmax kstep [nu ged_power]]]]
!
! Defaults: mean 100, std 10, skew 1 (symmetric; two-piece gamma otherwise),
! strikes 80 to 120 by 1, Student t nu = 5, GED and log GED power 1.5; spot =
! mean, rate 0, maturity 1, as in the Python program. Prints the distribution
! summary (mean, std, skewness, excess kurtosis, quantiles, mass at zero) and
! each family's Black implied vol by strike. The log Student t has no mean
! without truncation and is left out.
program terminal_dist_smile
    use, intrinsic :: iso_fortran_env, only: output_unit
    use qf_equity, only: dp, qf_call, qf_put, iv_result, bsm_implied_vol
    use qf_terminal_dist
    implicit none
    real(dp), parameter :: probs(5) = [0.001_dp, 0.01_dp, 0.5_dp, 0.99_dp, 0.999_dp]
    integer, parameter :: nfam = td_logged
    real(dp) :: arg(8), mean, std, skew, kmin, kmax, kstep, nu, pw, shape, m, s, sk, ku, k, v(nfam)
    type(terminal_dist) :: d(nfam)
    type(iv_result) :: iv
    integer :: i, j, nk, io, side
    character(len=32) :: word

    arg = [100.0_dp, 10.0_dp, 1.0_dp, 80.0_dp, 120.0_dp, 1.0_dp, 5.0_dp, 1.5_dp]
    do i = 1, min(command_argument_count(), 8)
        call get_command_argument(i, word)
        read(word, *, iostat=io) arg(i)
        if (io /= 0) error stop 'arguments: mean std skew kmin kmax kstep nu ged_power (numbers)'
    end do
    mean = arg(1)
    std = arg(2)
    skew = arg(3)
    kmin = arg(4)
    kmax = arg(5)
    kstep = arg(6)
    nu = arg(7)
    pw = arg(8)
    if (mean <= 0 .or. std <= 0 .or. skew <= 0 .or. kstep <= 0 .or. kmin <= 0 .or. kmax < kmin) &
        error stop 'need mean, std, skew, kmin, kstep > 0 and kmax >= kmin'
    if (nu <= 2) error stop 'nu must exceed 2 (finite variance)'
    if (pw <= 1) error stop 'ged_power must exceed 1 (finite log GED mean)'
    write(output_unit, '(a,f0.4,a,f0.4,a,f0.4,a,f0.3,a,f0.3)') 'mean ', mean, ', std ', std, ', skew gamma ', skew, &
        ', Student t nu ', nu, ', GED power ', pw
    write(output_unit, '(/,a)') 'distribution,loc,scale,mean,std,skewness,excess_kurtosis,q0.001,q0.01,q0.5,q0.99,q0.999,prob_0'
    do i = 1, nfam
        shape = 0
        if (i == td_student) shape = nu
        if (i == td_ged .or. i == td_logged) shape = pw
        d(i) = td_from_moments(i, mean, std, shape, skew)
        call td_moments(d(i), m, s, sk, ku)
        write(output_unit, '(a,",",es14.7,10(",",f0.6),",",es10.3)') td_name(i), d(i)%loc, d(i)%scale, m, s, sk, ku, &
            td_quantile(d(i), probs), td_cdf(d(i), 0.0_dp)
    end do
    write(output_unit, '(/,a)', advance='no') 'strike'
    do i = 1, nfam
        write(output_unit, '(",",a)', advance='no') td_name(i)
    end do
    write(output_unit, *)
    nk = nint((kmax - kmin)/kstep) + 1
    do j = 1, nk
        k = kmin + (j - 1)*kstep
        side = merge(qf_put, qf_call, k < mean)
        do i = 1, nfam
            iv = bsm_implied_vol(side, mean, k, 1.0_dp, 0.0_dp, 0.0_dp, td_price(side, d(i), k, 1.0_dp))
            v(i) = iv%vol
        end do
        write(output_unit, '(f0.4,*(",",f9.6))') k, v
    end do
end program terminal_dist_smile
