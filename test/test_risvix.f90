! RISVIX step 1 (qf_risvix):
! - Mittag-Leffler E_{alpha,beta}(-x) against 260-digit mpmath series values
!   (alpha 0.55 to 1, beta 1, 2 and alpha, x 0.3 to 25), and against
!   e^(-x), (1 - e^(-x))/x at alpha = 1;
! - the recurrence E_{a,b}(z) = 1/Gamma(b) + z E_{a,a+b}(z);
! - per-date state fit and the profiled (alpha, kappa) fit recover a synthetic
!   term-structure panel exactly, and the Markovian fit is worse on it.
program test_risvix
    use qf_equity, only: dp, qf_ok
    use qf_risvix
    implicit none
    integer, parameter :: nref = 60
    real(dp), parameter :: ref(4, nref) = reshape([ &
        [0.55_dp, 1.0_dp, 0.3_dp, 0.73317933083265791_dp], &
        [0.55_dp, 1.0_dp, 2.0_dp, 0.2457108013854201_dp], &
        [0.55_dp, 1.0_dp, 8.0_dp, 0.064438255526724063_dp], &
        [0.55_dp, 1.0_dp, 25.0_dp, 0.020456692839281771_dp], &
        [0.55_dp, 2.0_dp, 0.3_dp, 0.81726104312899814_dp], &
        [0.55_dp, 2.0_dp, 2.0_dp, 0.38256673147132209_dp], &
        [0.55_dp, 2.0_dp, 8.0_dp, 0.12731766077191462_dp], &
        [0.55_dp, 2.0_dp, 25.0_dp, 0.043692295531451485_dp], &
        [0.55_dp, 0.55_dp, 0.3_dp, 0.38316280449270111_dp], &
        [0.55_dp, 0.55_dp, 2.0_dp, 0.058993205672528025_dp], &
        [0.55_dp, 0.55_dp, 8.0_dp, 0.0044554422351275917_dp], &
        [0.55_dp, 0.55_dp, 25.0_dp, 0.00045259101805145475_dp], &
        [0.7_dp, 1.0_dp, 0.3_dp, 0.73154067570065075_dp], &
        [0.7_dp, 1.0_dp, 2.0_dp, 0.21378672701529727_dp], &
        [0.7_dp, 1.0_dp, 8.0_dp, 0.04606999238536238_dp], &
        [0.7_dp, 1.0_dp, 25.0_dp, 0.013806344377169999_dp], &
        [0.7_dp, 2.0_dp, 0.3_dp, 0.83242327082022613_dp], &
        [0.7_dp, 2.0_dp, 2.0_dp, 0.39683827965104413_dp], &
        [0.7_dp, 2.0_dp, 8.0_dp, 0.12866192138243878_dp], &
        [0.7_dp, 2.0_dp, 25.0_dp, 0.043489794580437572_dp], &
        [0.7_dp, 0.7_dp, 0.3_dp, 0.50431812480151068_dp], &
        [0.7_dp, 0.7_dp, 2.0_dp, 0.077358224338521228_dp], &
        [0.7_dp, 0.7_dp, 8.0_dp, 0.0044010656431003354_dp], &
        [0.7_dp, 0.7_dp, 25.0_dp, 0.00039889960023714226_dp], &
        [0.9_dp, 1.0_dp, 0.3_dp, 0.73584527664843058_dp], &
        [0.9_dp, 1.0_dp, 2.0_dp, 0.16352830001693005_dp], &
        [0.9_dp, 1.0_dp, 8.0_dp, 0.017095144580796809_dp], &
        [0.9_dp, 1.0_dp, 25.0_dp, 0.0045121471218401898_dp], &
        [0.9_dp, 2.0_dp, 0.3_dp, 0.8533749195002029_dp], &
        [0.9_dp, 2.0_dp, 2.0_dp, 0.41896056446508772_dp], &
        [0.9_dp, 2.0_dp, 8.0_dp, 0.12737741429596877_dp], &
        [0.9_dp, 2.0_dp, 25.0_dp, 0.041680754337726289_dp], &
        [0.9_dp, 0.9_dp, 0.3_dp, 0.66532303683405558_dp], &
        [0.9_dp, 0.9_dp, 2.0_dp, 0.11059802429320848_dp], &
        [0.9_dp, 0.9_dp, 8.0_dp, 0.0025808143045736159_dp], &
        [0.9_dp, 0.9_dp, 25.0_dp, 0.00017468551917377775_dp], &
        [0.99_dp, 1.0_dp, 0.3_dp, 0.74023850142995858_dp], &
        [0.99_dp, 1.0_dp, 2.0_dp, 0.13821728069806403_dp], &
        [0.99_dp, 1.0_dp, 8.0_dp, 0.0020917316290584047_dp], &
        [0.99_dp, 1.0_dp, 25.0_dp, 0.00043846033679165055_dp], &
        [0.99_dp, 2.0_dp, 0.3_dp, 0.86288497308249714_dp], &
        [0.99_dp, 2.0_dp, 2.0_dp, 0.43090282343436373_dp], &
        [0.99_dp, 2.0_dp, 8.0_dp, 0.12526689630972474_dp], &
        [0.99_dp, 2.0_dp, 25.0_dp, 0.040193773866606593_dp], &
        [0.99_dp, 0.99_dp, 0.3_dp, 0.73352060960897252_dp], &
        [0.99_dp, 0.99_dp, 2.0_dp, 0.1325004592158525_dp], &
        [0.99_dp, 0.99_dp, 8.0_dp, 0.00062269988269064595_dp], &
        [0.99_dp, 0.99_dp, 25.0_dp, 1.9009602985442287e-5_dp], &
        [1.0_dp, 1.0_dp, 0.3_dp, 0.74081822068171787_dp], &
        [1.0_dp, 1.0_dp, 2.0_dp, 0.13533528323661269_dp], &
        [1.0_dp, 1.0_dp, 8.0_dp, 0.00033546262790251184_dp], &
        [1.0_dp, 1.0_dp, 25.0_dp, 1.3887943864964021e-11_dp], &
        [1.0_dp, 2.0_dp, 0.3_dp, 0.86393926439427378_dp], &
        [1.0_dp, 2.0_dp, 2.0_dp, 0.43233235838169365_dp], &
        [1.0_dp, 2.0_dp, 8.0_dp, 0.12495806717151219_dp], &
        [1.0_dp, 2.0_dp, 25.0_dp, 0.039999999999444482_dp], &
        [1.0_dp, 1.0_dp, 0.3_dp, 0.74081822068171787_dp], &
        [1.0_dp, 1.0_dp, 2.0_dp, 0.13533528323661269_dp], &
        [1.0_dp, 1.0_dp, 8.0_dp, 0.00033546262790251184_dp], &
        [1.0_dp, 1.0_dp, 25.0_dp, 1.3887943864964021e-11_dp]], [4, nref])
    real(dp) :: e, err, err2, a, b, x
    integer :: i

    ! The contour rule is limited to ~5e-11 by rounding near the branch cut
    ! when alpha -> 1 and beta <= 1; beta = 2 (the term-structure weight) to ~1e-13.
    err = 0
    err2 = 0
    do i = 1, nref
        e = risvix_ml(ref(1,i), ref(2,i), ref(3,i))
        err = max(err, abs(e - ref(4,i))/max(abs(ref(4,i)), 1.0e-3_dp))
        if (ref(2,i) == 2) err2 = max(err2, abs(e - ref(4,i))/abs(ref(4,i)))
    end do
    print '(a,es10.2,a,es10.2)', 'Mittag-Leffler against mpmath (60 values): largest relative error', err, &
        '; beta = 2:', err2
    if (.not. (err <= 1.0e-10_dp .and. err2 <= 1.0e-12_dp)) error stop 'Mittag-Leffler against mpmath'
    err = 0
    do i = 1, 40
        x = 0.05_dp*i**1.5_dp
        err = max(err, abs(risvix_ml(1.0_dp, 1.0_dp, x) - exp(-x)), abs(risvix_ml(1.0_dp, 2.0_dp, x) - (1 - exp(-x))/x))
    end do
    print '(a,es10.2)', 'alpha = 1 against exponentials: largest error', err
    if (.not. (err <= 1.0e-13_dp)) error stop 'alpha = 1'
    err = 0
    do i = 1, 30
        a = 0.52_dp + 0.016_dp*i
        b = merge(1.0_dp, 2.0_dp, mod(i, 2) == 0)
        x = 0.1_dp*i
        err = max(err, abs(risvix_ml(a, b, x) - (1/gamma(b) - x*risvix_ml(a, a + b, x))))
    end do
    print '(a,es10.2)', 'recurrence E(a,b) = 1/Gamma(b) + z E(a,a+b): largest error', err
    if (.not. (err <= 1.0e-10_dp)) error stop 'recurrence'
    call synthetic()
    print '(a)', 'test_risvix: all passed'
contains
    subroutine synthetic()
        integer, parameter :: nd = 300
        real(dp), parameter :: tau(4) = [9.0_dp, 30.0_dp, 93.0_dp, 183.0_dp]/365
        real(dp) :: vix(nd, 4), v(nd), th(nd), u, sse
        type(risvix_term_fit_result) :: fit, lzz
        integer :: d

        do d = 1, nd
            u = real(d, dp)/nd
            v(d) = (0.11_dp + 0.25_dp*u**2 + 0.08_dp*sin(9*u))**2
            th(d) = (0.17_dp + 0.06_dp*cos(5*u))**2
            vix(d,:) = risvix_vix(0.82_dp, 5.5_dp, v(d), th(d), tau)
        end do
        call risvix_state_fit(risvix_weight(0.82_dp, 5.5_dp, tau), vix(7,:), u, x, sse)
        print '(a,2es10.2,es10.2)', 'state fit at the true (alpha, kappa): relative errors, sse', &
            abs(u/v(7) - 1), abs(x/th(7) - 1), sse
        if (.not. (abs(u/v(7) - 1) <= 1.0e-9_dp .and. abs(x/th(7) - 1) <= 1.0e-9_dp)) error stop 'state fit'
        fit = risvix_term_fit(vix, tau)
        lzz = risvix_term_fit(vix, tau, fix_alpha=1.0_dp)
        print '(a,f9.6,a,f9.5,a,es10.2,a,i0)', 'RISVIX fit: alpha', fit%alpha, ', kappa', fit%kappa, ', level mse', &
            fit%mse(1), ', evaluations ', fit%evaluations
        print '(a,f9.5,a,3es10.2)', 'Markovian fit: kappa', lzz%kappa, ', level, slope, curvature mse', lzz%mse
        if (fit%status /= qf_ok .or. lzz%status /= qf_ok) error stop 'status'
        if (.not. (abs(fit%alpha - 0.82_dp) <= 1.0e-5_dp .and. abs(fit%kappa/5.5_dp - 1) <= 1.0e-4_dp)) &
            error stop 'term-structure recovery'
        if (.not. (maxval(abs(fit%v/v - 1)) <= 1.0e-4_dp .and. fit%mse(1) <= 1.0e-12_dp)) error stop 'state recovery'
        if (.not. (lzz%mse(1) > 1.0e3_dp*max(fit%mse(1), 1.0e-15_dp))) error stop 'Markovian should fit worse'
    end subroutine synthetic
end program test_risvix
