! What predicts the volatility of VXX? (qf_vx_garch on one series)
!
!   vxx_vol_fit indices.csv [panel=vx_panel.csv]
!
! indices.csv: Date and VXX, VIX, VIX3M, VVIX columns (spy_vxx_vix.csv);
! missing values are carried forward. Returns are daily log changes of VXX
! from the first day its price changes. With tau held at 30 days the
! maturity factor is 1, so the model is
!   r_t = mu + sqrt(h_t) exp(sum_k gx_k x_{k,t-1}) z_t,  z Student t,
! h constant or NAGARCH, with covariates from the close before the return:
!   VVIX  log(VVIX/100)          VIX  log(VIX/20)
!   inv   log(VIX/VIX3M), > 0 when the index term structure is inverted
!   F30   log(F30/20), F30 the 30-day constant-maturity VIX future,
!         interpolated in time to expiry between monthly contracts (panel)
!   finv  log(F1/F2) of the first two monthly futures, > 0 when inverted
! The last two need the futures panel and are fitted on the overlap.
!
! Output: fits with log likelihood and robust (sandwich) standard errors;
! VXX volatility = c VVIX with c = sqrt(252 h) (h constant, power 1); a
! Vuong test of VIX against F30 as the level variable; a model-free check
! (forward 21-day realized volatility of VXX against VVIX and VIX); and the
! fullest model refitted without each stress episode.
program vxx_vol_fit
    use iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_dates, only: iso_day
    use qf_vx_garch
    implicit none
    integer, parameter :: c_vvix = 1, c_vix = 2, c_inv = 3, c_f30 = 4, c_finv = 5, ncol = 5
    character(len=5), parameter :: cname(ncol) = [character(len=5) :: 'VVIX', 'VIX', 'inv', 'F30', 'finv']
    character(len=1024) :: arg, index_file, panel_file
    character(len=10), allocatable :: dtext(:)
    integer, allocatable :: dnum(:)
    real(dp), allocatable :: vxx(:), vix(:), vix3m(:), vvix(:), f30(:), finv(:), spy(:)
    ! returns
    integer :: n
    integer, allocatable :: rdate(:), one(:)
    real(dp), allocatable :: ret(:), cov(:, :), tau(:), spys(:)
    logical, allocatable :: has_panel(:)
    type(vx_garch_params) :: base
    type(vx_garch_result) :: r(12), q(6)
    integer :: i, k, last_panel

    if (command_argument_count() < 1) error stop 'usage: vxx_vol_fit indices.csv [panel=vx_panel.csv]'
    call get_command_argument(1, index_file)
    panel_file = ''
    do i = 2, command_argument_count()
        call get_command_argument(i, arg)
        if (arg(1:6) == 'panel=') then
            panel_file = arg(7:)
        else
            error stop 'unknown argument'
        end if
    end do
    call read_indices(trim(index_file))
    allocate(f30(size(dnum)), finv(size(dnum)))
    f30 = -1
    finv = 0
    if (len_trim(panel_file) > 0) call read_panel(trim(panel_file))
    call make_returns()
    last_panel = 0
    do i = 1, n
        if (has_panel(i)) last_panel = i
    end do
    write(output_unit, '(a,a,a,a,a,i0,a)') 'VXX ', date_of(rdate(1)), ' to ', date_of(rdate(n)), ': ', n, &
        ' daily returns'
    if (last_panel > 0) write(output_unit, '(a,i0,a,a,a)') 'futures panel on ', count(has_panel), &
        ' of them (to ', date_of(rdate(last_panel)), ')'
    call correlations()

    ! base: Student t, tau = 30 (g = 1), maturity factor held
    base%nu = 6
    base%k1 = 1
    base%k2 = 10
    base%b = 1
    base%rho = 1
    base%mu = 0
    base%kind = vxg_nagarch
    base%alpha = 0.1_dp
    base%theta = -0.5_dp
    base%beta = 0.8_dp
    base%omega = sum(ret**2)/n*(1 - vx_garch_persistence(base))

    write(output_unit, '(/,a)') 'full sample: fit,loglik,free parameters,converged'
    call fit_model(r(1), .true., [integer ::], .false., 'constant')
    call fit_model(r(2), .true., [c_vvix], .false., 'constant + VVIX')
    call fit_model(r(3), .true., [c_vvix], .false., 'constant x VVIX (power 1)', power_one=.true.)
    call fit_model(r(4), .false., [integer ::], .false., 'NAGARCH')
    call fit_model(r(5), .false., [c_vvix], .false., 'NAGARCH + VVIX')
    call fit_model(r(6), .false., [c_vix], .false., 'NAGARCH + VIX')
    call fit_model(r(7), .false., [c_vvix, c_vix], .false., 'NAGARCH + VVIX + VIX')
    call fit_model(r(8), .false., [c_vix, c_inv], .false., 'NAGARCH + VIX + inv')
    call fit_model(r(9), .false., [c_vvix, c_vix, c_inv], .false., 'NAGARCH + VVIX + VIX + inv')
    write(output_unit, '(a,f0.4,a,f0.4,a)') 'VXX vol = c VVIX: c = ', r(3)%derived(3), ' (robust se ', &
        r(3)%derived_se_cluster(3), ')'
    call show(r(2), 'constant + VVIX')
    call show(r(5), 'NAGARCH + VVIX')
    call show(r(7), 'NAGARCH + VVIX + VIX')
    call show(r(9), 'NAGARCH + VVIX + VIX + inv')
    call vuong(r(5), [c_vvix], r(6), [c_vix], .false., 'VVIX against VIX (NAGARCH)')

    if (last_panel > 0) then
        write(output_unit, '(/,a)') 'futures overlap: fit,loglik,free parameters,converged'
        call fit_model(r(10), .false., [c_vix], .true., 'NAGARCH + VIX')
        call fit_model(r(11), .false., [c_f30], .true., 'NAGARCH + F30')
        call fit_model(r(12), .false., [c_vix, c_f30], .true., 'NAGARCH + VIX + F30')
        call vuong(r(10), [c_vix], r(11), [c_f30], .true., 'VIX against F30 (NAGARCH)')
        call show(r(12), 'NAGARCH + VIX + F30')
        call fit_model(r(10), .false., [c_f30, c_finv], .true., 'NAGARCH + F30 + finv')
        call show(r(10), 'NAGARCH + F30 + finv')
        call fit_model(r(11), .false., [c_vvix, c_f30, c_finv], .true., 'NAGARCH + VVIX + F30 + finv')
        call show(r(11), 'NAGARCH + VVIX + F30 + finv')
        call fit_model(r(12), .false., [c_vvix, c_vix, c_inv, c_finv], .true., 'NAGARCH + VVIX + VIX + inv + finv')
        call show(r(12), 'NAGARCH + VVIX + VIX + inv + finv')
    end if

    call spy_section()
    call realized_check()

    write(output_unit, '(/,a)') 'NAGARCH + VVIX + VIX + inv without each episode: episode,returns,gx_VVIX,se,'// &
        'gx_VIX,se,gx_inv,se'
    call episode('none', 0, 0)
    call episode('2018-02 to 2018-03', iso_day('2018-02-01'), iso_day('2018-03-31'))
    call episode('2020-02-20 to 2020-04', iso_day('2020-02-20'), iso_day('2020-04-30'))
    call episode('2022', iso_day('2022-01-01'), iso_day('2022-12-31'))
    call episode('2024-08', iso_day('2024-08-01'), iso_day('2024-08-31'))
    call episode('2025-04', iso_day('2025-04-01'), iso_day('2025-04-30'))
contains
    subroutine fit_model(res, constant, cols, overlap, title, power_one, d0, d1, spy_news, no_own)
        type(vx_garch_result), intent(out) :: res
        logical, intent(in) :: constant, overlap
        integer, intent(in) :: cols(:)
        character(*), intent(in) :: title
        logical, intent(in), optional :: power_one
        integer, intent(in), optional :: d0, d1
        logical, intent(in), optional :: spy_news, no_own
        type(vx_garch_data) :: d
        type(vx_garch_params) :: p
        logical :: free(vxg_np), use(n)
        real(dp) :: x(vxg_ncov, n)
        integer :: j

        x = 0
        do j = 1, size(cols)
            x(j, :) = cov(cols(j), :)
        end do
        use = .true.
        if (overlap) use = has_panel
        if (present(d0)) then
            if (d0 > 0) use = use .and. .not. (rdate >= d0 .and. rdate <= d1)
        end if
        call vx_garch_set_data(rdate, one, tau, ret, 0.0_dp, 1000.0_dp, d, x=x, use=use, s=spys)
        p = base
        p%constant = constant
        if (constant) p%omega = sum(ret**2)/n
        free = .false.
        free([vxg_mu, vxg_omega, vxg_nu, vxg_alpha, vxg_theta, vxg_beta]) = .true.
        do j = 1, size(cols)
            free(vxg_gx + j - 1) = .true.
        end do
        if (present(power_one)) then
            if (power_one) then
                free(vxg_gx) = .false.
                p%gx(1) = 1
                p%omega = sum(ret**2/exp(2*x(1, :)))/n
            end if
        end if
        if (present(spy_news)) then
            if (spy_news) then
                free([vxg_dneg, vxg_dpos]) = .true.
                p%d_neg = 0.02_dp
                p%d_pos = 0.0_dp
            end if
        end if
        if (present(no_own)) then
            if (no_own) then
                free([vxg_alpha, vxg_theta]) = .false.
                p%alpha = 0
                p%theta = 0
                p%beta = 0.8_dp
                p%d_neg = 0.1_dp
                p%omega = sum(ret**2)/n*(1 - vx_garch_persistence(p))
            end if
        end if
        call vx_garch_fit(d, p, free, res)
        if (.not. present(d0)) write(output_unit, '(a,",",f0.1,",",i0,",",l1)') title, res%loglik, count(res%free), &
            res%converged
    end subroutine fit_model

    ! Do S&P 500 shocks move VXX's next-day variance beyond VXX's own shock?
    subroutine spy_section()
        real(dp) :: zz(n), h(n), ll(n)
        type(vx_garch_data) :: d

        write(output_unit, '(/,a,f0.3,a)') 'S&P 500 news (s = SPY return / VIX-implied daily vol); '// &
            'correlation of SPY and VXX returns ', corr(spys*vix_daily(), ret), ''
        write(output_unit, '(a)') 'fit,loglik,free parameters,converged'
        call fit_model(q(1), .false., [integer ::], .false., 'NAGARCH (own news)')
        call fit_model(q(2), .false., [integer ::], .false., 'NAGARCH + SPY news', spy_news=.true.)
        call fit_model(q(3), .false., [integer ::], .false., 'SPY news only (alpha = 0)', spy_news=.true., &
            no_own=.true.)
        call fit_model(q(4), .false., [c_vvix, c_vix, c_inv], .false., 'NAGARCH + VVIX + VIX + inv')
        call fit_model(q(5), .false., [c_vvix, c_vix, c_inv], .false., 'NAGARCH + VVIX + VIX + inv + SPY news', &
            spy_news=.true.)
        write(output_unit, '(a,f0.1,a,f0.1,a,f0.1)') 'LR SPY news given own news: ', 2*(q(2)%loglik - q(1)%loglik), &
            '; with covariates: ', 2*(q(5)%loglik - q(4)%loglik), '; own news against SPY news (same parameter '// &
            'count): ', 2*(q(1)%loglik - q(3)%loglik)
        call show(q(2), 'NAGARCH + SPY news')
        call show(q(3), 'SPY news only')
        call show(q(5), 'NAGARCH + VVIX + VIX + inv + SPY news')
        ! correlation of the two standardized shocks under q(2)
        call vx_garch_set_data(rdate, one, tau, ret, 0.0_dp, 1000.0_dp, d, s=spys)
        call vx_garch_filter(q(2)%p, d, h, zz, ll)
        write(output_unit, '(a,f0.3,a,f0.3,a,f0.3)') 'corr(z_VXX, s_SPY) ', corr(zz, spys), &
            '; mean s^2 ', sum(spys**2)/n, '; mean s^2 on s < 0 days / all days ', &
            sum(spys**2, mask=spys < 0)/sum(spys**2)
    end subroutine spy_section

    function vix_daily() result(v)
        real(dp) :: v(n)

        v = 0.2_dp*exp(cov(c_vix, :))/sqrt(252.0_dp)
    end function vix_daily

    subroutine show(res, title)
        type(vx_garch_result), intent(in) :: res
        character(*), intent(in) :: title
        integer :: j

        write(output_unit, '(/,a,a)') title, ': parameter,value,se_naive,se_robust'
        do j = 1, vxg_np
            if (.not. res%free(j)) cycle
            write(output_unit, '(a,3(",",es12.5))') trim(vxg_names(j)), res%value(j), res%se_naive(j), &
                res%se_cluster(j)
        end do
        if (.not. res%p%constant) write(output_unit, '(a,2(",",f0.4,",",f0.4))') 'persistence,se,half-life (days),se', &
            res%derived(1), res%derived_se_cluster(1), res%derived(2), res%derived_se_cluster(2)
    end subroutine show

    ! Vuong test of two non-nested fits on the same returns: mean daily
    ! log-likelihood difference over its standard error (> 0 favours a)
    subroutine vuong(ra, ca, rb, cb, overlap, title)
        type(vx_garch_result), intent(in) :: ra, rb
        integer, intent(in) :: ca(:), cb(:)
        logical, intent(in) :: overlap
        character(*), intent(in) :: title
        real(dp) :: lla(n), llb(n), dl(n), m, s
        logical :: use(n)
        integer :: nu

        call loglik_vector(ra, ca, overlap, lla, use)
        call loglik_vector(rb, cb, overlap, llb, use)
        nu = count(use)
        dl = lla - llb
        m = sum(dl, mask=use)/nu
        s = sqrt(sum((dl - m)**2, mask=use)/(nu - 1))
        write(output_unit, '(a,a,f0.1,a,f0.2,a)') title, ': log-likelihood difference ', sum(dl, mask=use), &
            ', Vuong statistic ', sqrt(real(nu, dp))*m/s, ' (normal; > 0 favours the first)'
    end subroutine vuong

    subroutine loglik_vector(res, cols, overlap, ll, use)
        type(vx_garch_result), intent(in) :: res
        integer, intent(in) :: cols(:)
        logical, intent(in) :: overlap
        real(dp), intent(out) :: ll(:)
        logical, intent(out) :: use(:)
        type(vx_garch_data) :: d
        real(dp) :: x(vxg_ncov, n), h(n), z(n)
        integer :: j

        x = 0
        do j = 1, size(cols)
            x(j, :) = cov(cols(j), :)
        end do
        use = .true.
        if (overlap) use = has_panel
        call vx_garch_set_data(rdate, one, tau, ret, 0.0_dp, 1000.0_dp, d, x=x, use=use, s=spys)
        call vx_garch_filter(res%p, d, h, z, ll)
    end subroutine loglik_vector

    subroutine episode(title, d0, d1)
        character(*), intent(in) :: title
        integer, intent(in) :: d0, d1
        type(vx_garch_result) :: res
        integer :: m

        call fit_model(res, .false., [c_vvix, c_vix, c_inv], .false., title, d0=d0, d1=d1)
        m = n
        if (d0 > 0) m = n - count(rdate >= d0 .and. rdate <= d1)
        write(output_unit, '(a,",",i0,6(",",f0.3))') title, m, res%value(vxg_gx), res%se_cluster(vxg_gx), &
            res%value(vxg_gx + 1), res%se_cluster(vxg_gx + 1), res%value(vxg_gx + 2), res%se_cluster(vxg_gx + 2)
    end subroutine episode

    ! forward 21-day realized volatility of VXX against VVIX and VIX at the start
    subroutine realized_check()
        integer, parameter :: m = 21
        real(dp), allocatable :: rv(:), lv(:), lx(:)
        integer :: j, cnt

        allocate(rv(n), lv(n), lx(n))
        cnt = 0
        do j = 1, n - m + 1
            cnt = cnt + 1
            rv(cnt) = sqrt(252*sum(ret(j:j + m - 1)**2)/m)
            lv(cnt) = exp(cov(c_vvix, j))
            lx(cnt) = 0.2_dp*exp(cov(c_vix, j))
        end do
        write(output_unit, '(/,a,i0,a)') 'forward 21-day realized vol of VXX (', cnt, ' overlapping windows; '// &
            'every 21st for the non-overlapping slope and its se)'
        write(output_unit, '(a)') 'predictor,mean RV/predictor,median RV/predictor,corr(log),slope,se_nonoverlap,'// &
            'intercept,R2'
        call one_row('VVIX/100', lv(:cnt), rv, cnt, m)
        call one_row('VIX/100', lx(:cnt), rv, cnt, m)
    end subroutine realized_check

    subroutine one_row(name, pr, rv, cnt, m)
        character(*), intent(in) :: name
        real(dp), intent(in) :: pr(:), rv(:)
        integer, intent(in) :: cnt, m
        real(dp) :: ratio(size(pr)), x(size(pr)), y(size(pr)), b, a, r2, se
        real(dp), allocatable :: xs(:), ys(:)
        integer :: q

        ratio = rv(:cnt)/pr
        x = log(pr)
        y = log(rv(:cnt))
        call ols(x, y, a, b, r2, se)
        xs = [(x(q), q = 1, cnt, m)]
        ys = [(y(q), q = 1, cnt, m)]
        block
            real(dp) :: a2, b2, r22
            call ols(xs, ys, a2, b2, r22, se)
        end block
        call sort_r(ratio)
        write(output_unit, '(a,7(",",f0.3))') name, sum(ratio)/cnt, ratio(cnt/2), corr(x, y), b, se, a, r2
    end subroutine one_row

    pure subroutine ols(x, y, a, b, r2, se)
        real(dp), intent(in) :: x(:), y(:)
        real(dp), intent(out) :: a, b, r2, se
        real(dp) :: mx, my, sxx, sxy, e(size(x))

        mx = sum(x)/size(x)
        my = sum(y)/size(y)
        sxx = sum((x - mx)**2)
        sxy = sum((x - mx)*(y - my))
        b = sxy/sxx
        a = my - b*mx
        e = y - a - b*x
        r2 = 1 - sum(e**2)/sum((y - my)**2)
        se = sqrt(sum(e**2)/(size(x) - 2)/sxx)
    end subroutine ols

    subroutine correlations()
        integer :: a, b

        write(output_unit, '(/,a)') 'correlations of the covariates (full sample; F30 and finv on the overlap)'
        write(output_unit, '(6x,5a8)') cname
        do a = 1, ncol
            write(output_unit, '(a6,5f8.3)') cname(a), (corr_masked(cov(a, :), cov(b, :), a >= c_f30 .or. b >= c_f30), &
                b = 1, ncol)
        end do
        write(output_unit, '(a,i0,a,i0,a)') 'inverted index term structure (VIX > VIX3M) on ', count(cov(c_inv, :) > 0), &
            ' days; inverted futures (F1 > F2) on ', count(cov(c_finv, :) > 0 .and. has_panel), ' days'
    end subroutine correlations

    real(dp) function corr_masked(x, y, overlap) result(c)
        real(dp), intent(in) :: x(:), y(:)
        logical, intent(in) :: overlap

        if (overlap) then
            if (count(has_panel) < 3) then
                c = 0
                return
            end if
            c = corr(pack(x, has_panel), pack(y, has_panel))
        else
            c = corr(x, y)
        end if
    end function corr_masked

    pure real(dp) function corr(x, y) result(c)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my

        mx = sum(x)/size(x)
        my = sum(y)/size(y)
        c = sum((x - mx)*(y - my))/sqrt(sum((x - mx)**2)*sum((y - my)**2))
    end function corr

    subroutine sort_r(x)
        real(dp), intent(inout) :: x(:)
        real(dp) :: t
        integer :: j, l

        do j = 2, size(x)
            t = x(j)
            l = j - 1
            do while (l >= 1)
                if (x(l) <= t) exit
                x(l + 1) = x(l)
                l = l - 1
            end do
            x(l + 1) = t
        end do
    end subroutine sort_r

    function date_of(dn) result(s)
        integer, intent(in) :: dn
        character(len=10) :: s
        integer :: j

        j = findloc(dnum, dn, 1)
        s = dtext(j)
    end function date_of

    ! returns of VXX from its first price change; covariates at the start
    subroutine make_returns()
        integer, allocatable :: iv(:)
        integer :: j, first

        iv = pack([(j, j = 1, size(dnum))], vxx > 0)
        first = 2
        do while (first <= size(iv))
            if (vxx(iv(first)) /= vxx(iv(first - 1))) exit
            first = first + 1
        end do
        n = size(iv) - first + 1
        allocate(rdate(n), one(n), ret(n), cov(ncol, n), tau(n), has_panel(n), spys(n))
        one = 1
        tau = 30
        do j = 1, n
            associate(a => iv(first + j - 2), b => iv(first + j - 1))
                rdate(j) = dnum(a)
                ret(j) = log(vxx(b)/vxx(a))
                ! S&P 500 shock: SPY return over the daily volatility VIX implied
                spys(j) = log(spy(b)/spy(a))/(vix(a)/100/sqrt(252.0_dp))
                cov(c_vvix, j) = log(vvix(a)/100)
                cov(c_vix, j) = log(vix(a)/20)
                cov(c_inv, j) = log(vix(a)/vix3m(a))
                has_panel(j) = f30(a) > 0
                cov(c_f30, j) = merge(log(max(f30(a), 1.0e-9_dp)/20), 0.0_dp, f30(a) > 0)
                cov(c_finv, j) = merge(finv(a), 0.0_dp, f30(a) > 0)
            end associate
        end do
    end subroutine make_returns

    ! Date column and named columns; empty fields carried forward (VXX left 0)
    subroutine read_indices(file)
        character(*), intent(in) :: file
        character(len=4096) :: line
        character(len=64) :: f(32)
        integer :: u, io, nf, j, cap, m, ix(6)
        character(len=5), parameter :: want(6) = [character(len=5) :: 'Date', 'VXX', 'VIX', 'VIX3M', 'VVIX', 'SPY']
        real(dp) :: lastv(6), v

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the indices file'
        read(u, '(a)') line
        call split(line, f, nf)
        do j = 1, 6
            ix(j) = 0
            do m = 1, nf
                if (trim(f(m)) == trim(want(j))) ix(j) = m
            end do
            if (ix(j) == 0) error stop 'indices file needs Date, VXX, VIX, VIX3M, VVIX and SPY columns'
        end do
        cap = 16384
        allocate(dtext(cap), dnum(cap), vxx(cap), vix(cap), vix3m(cap), vvix(cap), spy(cap))
        lastv = 0
        m = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, f, nf)
            m = m + 1
            if (m > cap) error stop 'too many rows'
            dtext(m) = f(ix(1))(1:10)
            dnum(m) = iso_day(dtext(m))
            do j = 2, 6
                if (len_trim(f(ix(j))) > 0) then
                    read(f(ix(j)), *) v
                    if (j == 2) then
                        vxx(m) = v
                    else
                        lastv(j) = v
                    end if
                else if (j == 2) then
                    vxx(m) = 0
                end if
            end do
            vix(m) = lastv(3)
            vix3m(m) = lastv(4)
            vvix(m) = lastv(5)
            spy(m) = lastv(6)
        end do
        close(u)
        dtext = dtext(:m)
        dnum = dnum(:m)
        vxx = vxx(:m)
        vix = vix(:m)
        vix3m = vix3m(:m)
        vvix = vvix(:m)
        spy = spy(:m)
    end subroutine read_indices

    ! F30 (linear in days to expiry between the monthly contracts around 30
    ! days; the front one if it is past 30) and log(F1/F2) for each date
    subroutine read_panel(file)
        character(*), intent(in) :: file
        character(len=512) :: line
        character(len=10) :: ds, es, cur
        real(dp) :: days, price, td(40), tp(40)
        integer :: u, io, monthly, nc

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the panel'
        read(u, '(a)') line
        cur = ''
        nc = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) then
                call finish(cur, td, tp, nc)
                exit
            end if
            read(line, *) ds, es, monthly, days, price
            if (ds /= cur) then
                call finish(cur, td, tp, nc)
                cur = ds
                nc = 0
            end if
            if (monthly == 1 .and. days >= 1 .and. price > 0 .and. nc < 40) then
                nc = nc + 1
                td(nc) = days
                tp(nc) = price
            end if
        end do
        close(u)
    end subroutine read_panel

    subroutine finish(ds2, td, tp, nc)
        character(*), intent(in) :: ds2
        real(dp), intent(in) :: td(:), tp(:)
        integer, intent(in) :: nc
        integer :: j, k3, o(40), t
        real(dp) :: w

        if (len_trim(ds2) == 0 .or. nc < 2) return
        o(:nc) = [(j, j = 1, nc)]
        do j = 2, nc
            t = o(j)
            k3 = j - 1
            do while (k3 >= 1)
                if (td(o(k3)) <= td(t)) exit
                o(k3 + 1) = o(k3)
                k3 = k3 - 1
            end do
            o(k3 + 1) = t
        end do
        j = findloc(dnum, iso_day(ds2), 1)
        if (j == 0) return
        finv(j) = log(tp(o(1))/tp(o(2)))
        if (td(o(1)) >= 30) then
            f30(j) = tp(o(1))
            return
        end if
        do k3 = 1, nc - 1
            if (td(o(k3)) <= 30 .and. td(o(k3 + 1)) >= 30) then
                w = (30 - td(o(k3)))/(td(o(k3 + 1)) - td(o(k3)))
                f30(j) = (1 - w)*tp(o(k3)) + w*tp(o(k3 + 1))
                return
            end if
        end do
    end subroutine finish

    subroutine split(line, f, nf)
        character(*), intent(in) :: line
        character(len=64), intent(out) :: f(:)
        integer, intent(out) :: nf
        integer :: a, b

        nf = 0
        a = 1
        f = ''
        do
            b = index(line(a:), ',')
            nf = nf + 1
            if (b == 0) then
                f(nf) = adjustl(line(a:len_trim(line)))
                exit
            end if
            f(nf) = adjustl(line(a:a + b - 2))
            a = a + b
            if (nf == size(f)) exit
        end do
    end subroutine split
end program vxx_vol_fit
