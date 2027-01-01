! spx_return_form: are S&P 500 simple returns closer to normal than log
! returns, alone and jointly with changes in log VIX?
!
!   spx_return_form [spy_gspc_vix_indices.csv]
!
! Reads Date and the GSPC and VIX closes (the repo's Yahoo file). Sections:
!   1. moments of simple and log returns at 1, 5 and 21 days
!      (non-overlapping), with the Jarque-Bera statistic
!   2. Box-Cox profile likelihood: x = (R^lambda - 1)/lambda with R the gross
!      daily return (lambda = 1 simple, 0 log), fitted by Gaussian GJR-GARCH,
!      plus the Jacobian (lambda - 1) sum ln R so that every lambda is a
!      density for the same R. A CEV price with local vol sigma S^beta has
!      constant-vol increments in S^(1-beta), so lambda plays the role of
!      1 - beta over one day. Moments of the GARCH-standardized residuals.
!   3. joint normality with z_v, the GJR-GARCH-standardized change in ln VIX:
!      correlation, Mardia's bivariate skewness and kurtosis, correlation in
!      the tails and by year
!   4. leverage: regression of the change in ln VIX on the index return. In a
!      model with local vol sigma S^(beta-1) and no other spot-vol link the
!      slope would be beta - 1; the normal model (beta = 0) gives -1.
program spx_return_form
    use qf_equity, only: dp
    use qf_garch_fit, only: gjr_garch_fit, gjr_garch_fit_result
    use qf_bfgs, only: bfgs_minimize_fd
    use, intrinsic :: iso_fortran_env, only: output_unit
    implicit none

    character(len=:), allocatable :: path
    character(len=10), allocatable :: dates(:)
    real(dp), allocatable :: s(:), vix(:), lr(:), gr(:), dv(:), zs(:), zl(:), zv(:), zb(:), x(:)
    real(dp) :: lam_best, lam_t, a, b, fa, fb
    logical :: use_t
    real(dp), allocatable :: yfit(:)
    integer :: n, i, h, k, nargs
    character(len=512) :: arg
    real(dp), parameter :: grid(12) = [-1.0_dp, -0.5_dp, 0.0_dp, 0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp, 3.0_dp, &
        4.0_dp, 6.0_dp, 8.0_dp, 12.0_dp]
    integer, parameter :: hz(3) = [1, 5, 21]

    path = 'spy_gspc_vix_indices.csv'
    nargs = command_argument_count()
    if (nargs >= 1) then
        call get_command_argument(1, arg)
        path = trim(arg)
    end if
    call read_data(path, dates, s, vix)
    n = size(s)
    write(output_unit, '(a,i0,a,a,a,a,a,a)') 'spx_return_form: ', n, ' days ', dates(1), ' to ', dates(n), ', ', path

    ! 1. moments
    write(output_unit, '(/a)') '1. Moments of S&P 500 returns (non-overlapping; excess kurtosis; JB = Jarque-Bera)'
    write(output_unit, '(a)') '   days      n   form      mean pct    sd pct     skew   ex kurt         JB'
    do k = 1, size(hz)
        h = hz(k)
        gr = [(s(i)/s(i-h) - 1, i = 1 + h, n, h)]
        lr = log(1 + gr)
        call moments_line(h, 'simple', 100*gr)
        call moments_line(h, 'log   ', 100*lr)
    end do

    ! 2. Box-Cox
    gr = s(2:n)/s(1:n-1)
    lr = log(gr)
    use_t = .false.
    call box_cox_section('2. Box-Cox profile likelihood, daily, Gaussian GJR-GARCH on demeaned x = (R^lambda - 1)/lambda', &
        lam_best)
    use_t = .true.
    call box_cox_section('2b. The same with Student-t GJR-GARCH (t degrees of freedom fitted at each lambda)', lam_t)
    use_t = .false.

    write(output_unit, '(/a)') '   GARCH-standardized residuals      skew   ex kurt         JB   share |z|>4'
    zs = standardized(gr - 1)
    zl = standardized(lr)
    x = box_cox(lr, lam_best)
    zb = standardized(x)
    call z_line('   simple (lambda = 1)        ', zs)
    call z_line('   log (lambda = 0)           ', zl)
    call z_line('   best lambda, Gaussian      ', zb)
    call z_line('   best lambda, t             ', standardized(box_cox(lr, lam_t)))

    ! 3. joint with VIX
    dv = log(vix(2:n)/vix(1:n-1))
    zv = standardized(dv)
    write(output_unit, '(/a)') '3. Joint with z_v, the GJR-GARCH-standardized change in ln VIX (daily)'
    write(output_unit, '(a)') '   return form        corr   Mardia skew   Mardia kurt   corr z<-1   corr |z|<1   corr z>1'// &
        '   sd of yearly corr'
    write(output_unit, '(a)') '   (bivariate normal: Mardia skew 0, kurt 8)'
    call joint_line('   simple          ', zs, zv)
    call joint_line('   log             ', zl, zv)
    call joint_line('   best lambda     ', zb, zv)

    ! 4. leverage
    write(output_unit, '(/a)') '4. Leverage: change in ln VIX on the index return (OLS, non-overlapping)'
    write(output_unit, '(a)') '   days      n   slope on simple   slope on log      R2   implied beta = 1 + slope   '// &
        'share a beta = 0 model explains'
    do k = 1, size(hz)
        h = hz(k)
        gr = [(s(i)/s(i-h) - 1, i = 1 + h, n, h)]
        lr = log(1 + gr)
        dv = [(log(vix(i)/vix(i-h)), i = 1 + h, n, h)]
        call ols1(gr, dv, a, fa)
        call ols1(lr, dv, b, fb)
        write(output_unit, '(i6,i7,f14.2,f15.2,f11.3,f18.2,f27.3)') h, size(gr), a, b, fb, 1 + b, -1/b
    end do
    write(output_unit, '(a)') '   (slope of the change in ln VIX on the return: -1 is what a normal model with'// &
        ' constant normal vol gives)'

contains

    subroutine read_data(file, d, px, vx)
        character(len=*), intent(in) :: file
        character(len=10), allocatable, intent(out) :: d(:)
        real(dp), allocatable, intent(out) :: px(:), vx(:)
        integer :: u, ios, cnt, j, p0, nf
        character(len=512) :: line
        character(len=64) :: f(12)
        real(dp) :: g, v
        allocate(d(20000), px(20000), vx(20000))
        open(newunit=u, file=file, status='old', action='read')
        read(u, '(a)') line
        cnt = 0
        do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            nf = 0
            p0 = 1
            f = ''
            do j = 1, len_trim(line) + 1
                if (j > len_trim(line) .or. line(j:j) == ',') then
                    nf = nf + 1
                    if (nf <= size(f)) f(nf) = line(p0:j-1)
                    p0 = j + 1
                end if
            end do
            if (nf < 6) cycle
            if (len_trim(f(3)) == 0 .or. len_trim(f(6)) == 0) cycle
            read(f(3), *, iostat=ios) g
            if (ios /= 0) cycle
            read(f(6), *, iostat=ios) v
            if (ios /= 0) cycle
            cnt = cnt + 1
            d(cnt) = f(1)(1:10)
            px(cnt) = g
            vx(cnt) = v
        end do
        close(u)
        d = d(1:cnt)
        px = px(1:cnt)
        vx = vx(1:cnt)
    end subroutine read_data

    subroutine stats(y, m, sd, sk, ku)
        real(dp), intent(in) :: y(:)
        real(dp), intent(out) :: m, sd, sk, ku
        real(dp) :: d(size(y))
        m = sum(y)/size(y)
        d = y - m
        sd = sqrt(sum(d**2)/size(y))
        sk = sum(d**3)/size(y)/sd**3
        ku = sum(d**4)/size(y)/sd**4 - 3
    end subroutine stats

    subroutine moments_line(hh, form, y)
        integer, intent(in) :: hh
        character(len=*), intent(in) :: form
        real(dp), intent(in) :: y(:)
        real(dp) :: m, sd, sk, ku
        call stats(y, m, sd, sk, ku)
        write(output_unit, '(i6,i7,3x,a,2f11.4,2f9.3,f11.1)') hh, size(y), form, m, sd, sk, ku, &
            size(y)/6.0_dp*(sk**2 + ku**2/4)
    end subroutine moments_line

    pure function box_cox(l, lm) result(y)
        real(dp), intent(in) :: l(:), lm
        real(dp) :: y(size(l))
        if (abs(lm) < 1.0e-10_dp) then
            y = l
        else
            y = (exp(lm*l) - 1)/lm
        end if
    end function box_cox

    subroutine box_cox_section(title, lbest)
        character(len=*), intent(in) :: title
        real(dp), intent(out) :: lbest
        real(dp) :: llg(size(grid)), lo, hi, fbest, l0, l1, nu
        integer :: kk, nb, isplit
        write(output_unit, '(/a)') title
        write(output_unit, '(a)') '   lambda    log-lik   (lambda = 1 simple, 0 log; lambda ~ 1 - beta of a CEV local vol)'
        do kk = 1, size(grid)
            llg(kk) = profile(grid(kk), lr, nu)
            if (use_t) then
                write(output_unit, '(f9.2,f11.1,a,f6.2)') grid(kk), llg(kk), '   t dof ', nu
            else
                write(output_unit, '(f9.2,f11.1)') grid(kk), llg(kk)
            end if
        end do
        nb = maxloc(llg, 1)
        lo = grid(max(1, nb - 1))
        hi = grid(min(size(grid), nb + 1))
        call golden(lr, lo, hi, lbest, fbest)
        l0 = profile(0.0_dp, lr)
        l1 = profile(1.0_dp, lr)
        write(output_unit, '(a,f7.3,a,f11.1)') '   maximum at lambda = ', lbest, ', log-lik ', fbest
        write(output_unit, '(a,f9.1,a,f9.1)') '   LR against lambda = 0 (log): ', 2*(fbest - l0), &
            ';  against lambda = 1 (simple): ', 2*(fbest - l1)
        isplit = count(dates(2:n) < '2008-01-01')
        write(output_unit, '(a)') '   subperiod                 best lambda   LR vs 0   LR vs 1'
        call sub_line('   1990-2007               ', lr(1:isplit))
        call sub_line('   2008-2026               ', lr(isplit+1:))
        call sub_line('   2008-2026 without 2020  ', pack(lr(isplit+1:), dates(isplit+2:n) < '2020-01-01' .or. &
            dates(isplit+2:n) > '2020-12-31'))
    end subroutine box_cox_section

    real(dp) function profile(lm, l, nu_out)
        real(dp), intent(in) :: lm, l(:)
        real(dp), intent(out), optional :: nu_out
        real(dp) :: y(size(l)), p(5), f, sg
        type(gjr_garch_fit_result) :: fit
        integer :: iters
        logical :: conv
        y = box_cox(l, lm)
        y = y - sum(y)/size(y)
        fit = gjr_garch_fit(y)
        if (use_t) then
            yfit = y
            sg = 1 - fit%alpha - fit%gamma/2 - fit%beta
            p = [log(fit%omega), log(fit%alpha/sg), log(fit%gamma/2/sg), log(fit%beta/sg), log(6.0_dp)]
            call bfgs_minimize_fd(t_nll, p, 200, 1.0e-4_dp, f, iters, conv)
            profile = -f + (lm - 1)*sum(l)
            if (present(nu_out)) nu_out = 2 + exp(p(5))
        else
            profile = fit%loglik + (lm - 1)*sum(l)
            if (present(nu_out)) nu_out = 0
        end if
    end function profile

    ! Student-t GJR-GARCH negative log-likelihood of yfit (unit-variance t)
    subroutine t_nll(p, f)
        real(dp), intent(in) :: p(:)
        real(dp), intent(out) :: f
        real(dp) :: om, al, ga, be, sg, nu, hv, c0
        integer :: t
        om = exp(p(1))
        sg = 1 + exp(p(2)) + exp(p(3)) + exp(p(4))
        al = exp(p(2))/sg
        ga = 2*exp(p(3))/sg
        be = exp(p(4))/sg
        nu = 2 + exp(p(5))
        c0 = log_gamma((nu + 1)/2) - log_gamma(nu/2) - 0.5_dp*log(acos(-1.0_dp)*(nu - 2))
        hv = om/(1 - al - ga/2 - be)
        f = 0
        do t = 1, size(yfit)
            if (t > 1) hv = om + (al + merge(ga, 0.0_dp, yfit(t-1) < 0))*yfit(t-1)**2 + be*hv
            f = f - (c0 - 0.5_dp*log(hv) - (nu + 1)/2*log(1 + yfit(t)**2/((nu - 2)*hv)))
        end do
    end subroutine t_nll

    subroutine golden(l, lo, hi, xbest, fbest)
        real(dp), intent(in) :: l(:), lo, hi
        real(dp), intent(out) :: xbest, fbest
        real(dp), parameter :: gr_ = 0.6180339887498949_dp
        real(dp) :: a_, b_, x1, x2, f1, f2
        integer :: it
        a_ = lo
        b_ = hi
        x1 = b_ - gr_*(b_ - a_)
        x2 = a_ + gr_*(b_ - a_)
        f1 = profile(x1, l)
        f2 = profile(x2, l)
        do it = 1, 30
            if (f1 > f2) then
                b_ = x2
                x2 = x1
                f2 = f1
                x1 = b_ - gr_*(b_ - a_)
                f1 = profile(x1, l)
            else
                a_ = x1
                x1 = x2
                f1 = f2
                x2 = a_ + gr_*(b_ - a_)
                f2 = profile(x2, l)
            end if
            if (b_ - a_ < 1.0e-3_dp) exit
        end do
        if (f1 > f2) then
            xbest = x1
            fbest = f1
        else
            xbest = x2
            fbest = f2
        end if
    end subroutine golden

    subroutine sub_line(label, l)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: l(:)
        real(dp) :: xb, fbst
        call golden(l, -2.0_dp, 16.0_dp, xb, fbst)
        write(output_unit, '(a,f11.3,2f10.1)') label, xb, 2*(fbst - profile(0.0_dp, l)), 2*(fbst - profile(1.0_dp, l))
    end subroutine sub_line

    ! demean, fit GJR-GARCH, return y/sqrt(h)
    function standardized(y0) result(z)
        real(dp), intent(in) :: y0(:)
        real(dp) :: z(size(y0)), y(size(y0)), hv
        type(gjr_garch_fit_result) :: fit
        integer :: t
        y = y0 - sum(y0)/size(y0)
        fit = gjr_garch_fit(y)
        hv = fit%omega/(1 - fit%alpha - fit%gamma/2 - fit%beta)
        do t = 1, size(y)
            if (t > 1) hv = fit%omega + (fit%alpha + merge(fit%gamma, 0.0_dp, y(t-1) < 0))*y(t-1)**2 + fit%beta*hv
            z(t) = y(t)/sqrt(hv)
        end do
    end function standardized

    subroutine z_line(label, z)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: z(:)
        real(dp) :: m, sd, sk, ku
        call stats(z, m, sd, sk, ku)
        write(output_unit, '(a,2f9.3,f11.1,f13.5)') label, sk, ku, size(z)/6.0_dp*(sk**2 + ku**2/4), &
            count(abs(z) > 4)/real(size(z), dp)
    end subroutine z_line

    real(dp) function corr(a_, b_)
        real(dp), intent(in) :: a_(:), b_(:)
        real(dp) :: da(size(a_)), db(size(b_))
        da = a_ - sum(a_)/size(a_)
        db = b_ - sum(b_)/size(b_)
        corr = sum(da*db)/sqrt(sum(da**2)*sum(db**2))
    end function corr

    subroutine joint_line(label, zr, zvv)
        character(len=*), intent(in) :: label
        real(dp), intent(in) :: zr(:), zvv(:)
        real(dp) :: m1, m2, c11, c12, c22, det, i11, i12, i22, b1, b2, d1, d2, dij, yc(40)
        real(dp), allocatable :: e1(:), e2(:)
        integer :: nn, ii, jj, ny, yr, y0
        logical, allocatable :: sel(:)
        nn = size(zr)
        m1 = sum(zr)/nn
        m2 = sum(zvv)/nn
        e1 = zr - m1
        e2 = zvv - m2
        c11 = sum(e1*e1)/nn
        c12 = sum(e1*e2)/nn
        c22 = sum(e2*e2)/nn
        det = c11*c22 - c12**2
        i11 = c22/det
        i22 = c11/det
        i12 = -c12/det
        b2 = 0
        b1 = 0
        do ii = 1, nn
            d1 = e1(ii)
            d2 = e2(ii)
            b2 = b2 + (i11*d1*d1 + 2*i12*d1*d2 + i22*d2*d2)**2
            do jj = 1, nn
                dij = i11*d1*e1(jj) + i12*(d1*e2(jj) + d2*e1(jj)) + i22*d2*e2(jj)
                b1 = b1 + dij**3
            end do
        end do
        b1 = b1/real(nn, dp)**2
        b2 = b2/nn
        ! yearly correlations
        ny = 0
        read(dates(2)(1:4), *) y0
        do yr = y0, y0 + 39
            sel = dates(2:n)(1:4) == year_str(yr)
            if (count(sel) < 100) cycle
            ny = ny + 1
            yc(ny) = corr(pack(zr, sel), pack(zvv, sel))
        end do
        write(output_unit, '(a,f8.3,2f14.3,3f12.3,f14.3)') label, corr(zr, zvv), b1, b2, &
            corr(pack(zr, zr < -1), pack(zvv, zr < -1)), corr(pack(zr, abs(zr) <= 1), pack(zvv, abs(zr) <= 1)), &
            corr(pack(zr, zr > 1), pack(zvv, zr > 1)), &
            sqrt(sum((yc(1:ny) - sum(yc(1:ny))/ny)**2)/(ny - 1))
    end subroutine joint_line

    function year_str(yr) result(str)
        integer, intent(in) :: yr
        character(len=4) :: str
        write(str, '(i4)') yr
    end function year_str

    subroutine ols1(xx, yy, slope, r2)
        real(dp), intent(in) :: xx(:), yy(:)
        real(dp), intent(out) :: slope, r2
        real(dp) :: dx(size(xx)), dy(size(yy))
        dx = xx - sum(xx)/size(xx)
        dy = yy - sum(yy)/size(yy)
        slope = sum(dx*dy)/sum(dx**2)
        r2 = sum(dx*dy)**2/(sum(dx**2)*sum(dy**2))
    end subroutine ols1

end program spx_return_form
