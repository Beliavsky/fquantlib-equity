! Fit the N-factor Gaussian commodity model (qf_commodity_nf) by Kalman
! filter to a futures panel from tools/futures_panel.py.
!
! usage: commodity_nf_fit panel.txt N [--seasonal none|monthly|hK] [--stochastic-seasonal] [--seasonal-vol K]
!            [--start YYYY-MM-DD] [--forecast H] [--options D]
!            [--end YYYY-MM-DD] [--holdout j1,j2,...] [--starts S] [--states out.csv]
!
! N = 1 to 4 factors. --seasonal monthly fits one value per delivery month
! present in the panel; hK fits K harmonics (K <= 5; at mid-month delivery
! the 6th sine is zero, and monthly is the full seasonal). --holdout lists tenor
! columns (1-based) left out of the likelihood and priced out of sample at
! the filtered state. --starts (default 2) sets how many starting points
! (different mean-reversion speeds) are tried. --stochastic-seasonal adds
! two states that move the annual cycle's amplitude and phase. --seasonal-vol K
! (1 to 3) makes the variance of the price factors vary with calendar time,
! sigma_i^2 (1 + sum_h a_h cos 2 pi h t + b_h sin 2 pi h t); the report then
! compares the model volatility by calendar month with the sample volatility
! of weekly log changes of the first contract (weeks without a roll), both
! relative to their year average. --forecast H prints, from the last date,
! the forecast H weeks ahead of each contract still trading then: median
! price exp(mean) and 90% interval exp(mean -+ 1.645 sd), with state and
! process uncertainty (cnf_forecast). --options D prices, from the last date,
! at-the-money options expiring D calendar days before each contract's last
! trading day (Black with the model variance, qf_commodity_options) and
! at-the-money calendar-spread calls of contract 2 against each later
! contract (quoted futures prices, model variances and correlations), and prints the model implied volatility of a 3-month option by
! the calendar month in which it starts. Prints the estimates with
! sandwich and Hessian standard errors, log-likelihood, AIC and BIC,
! half-lives, the seasonal by delivery month, and per tenor the model
! volatility of ln F, the measurement s.d. and the pricing errors.
program commodity_nf_fit
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_commodity_nf
    use qf_commodity_options
    use qf_equity, only: qf_call
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none
    character(len=512) :: path, arg, states_path, holdout
    character(len=10) :: first, last
    character(len=16) :: seasonal
    type(s97_panel) :: pn
    type(cnf_params), allocatable :: st(:)
    type(cnf_params) :: base
    type(cnf_result) :: res
    integer :: nf, na, i, k, season, nharm, nstart, nvharm, nfc, nopt
    logical, allocatable :: use(:)
    logical :: ok, mo(12), sseas
    real(dp) :: kap(3, 3)

    na = command_argument_count()
    if (na < 2) then
        write(error_unit, '(a)') 'usage: commodity_nf_fit panel.txt N [--seasonal none|monthly|hK] [--stochastic-seasonal] ' &
            //'[--start D] [--end D] [--holdout j1,j2] [--starts S] [--states out.csv]'
        error stop 1
    end if
    call get_command_argument(1, path)
    call get_command_argument(2, arg)
    read(arg, *) nf
    if (nf < 1 .or. nf > cnf_max_factors) error stop 'N must be 1 to 4'
    seasonal = 'none'
    first = '0000-00-00'
    last = '9999-99-99'
    holdout = ''
    states_path = ''
    nstart = 2
    i = 3
    sseas = .false.
    nvharm = 0
    nfc = 0
    nopt = -1
    do while (i <= na)
        call get_command_argument(i, arg)
        if (trim(arg) == '--stochastic-seasonal') then
            sseas = .true.
            i = i + 1
            cycle
        end if
        select case (trim(arg))
        case ('--seasonal')
            call get_command_argument(i + 1, seasonal)
        case ('--start')
            call get_command_argument(i + 1, first)
        case ('--end')
            call get_command_argument(i + 1, last)
        case ('--holdout')
            call get_command_argument(i + 1, holdout)
        case ('--starts')
            call get_command_argument(i + 1, arg)
            read(arg, *) nstart
        case ('--seasonal-vol')
            call get_command_argument(i + 1, arg)
            read(arg, *) nvharm
            if (nvharm < 1 .or. nvharm > 3) error stop 'seasonal-vol harmonics must be 1 to 3'
        case ('--options')
            call get_command_argument(i + 1, arg)
            read(arg, *) nopt
        case ('--forecast')
            call get_command_argument(i + 1, arg)
            read(arg, *) nfc
        case ('--states')
            call get_command_argument(i + 1, states_path)
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    nstart = max(1, min(3, nstart))

    call s97_read_panel(path, pn, ok, first, last)
    if (.not. ok) error stop 'cannot read the panel'
    allocate(use(pn%m))
    use = .true.
    if (len_trim(holdout) > 0) then
        do k = 1, len_trim(holdout)
            if (holdout(k:k) == ',') holdout(k:k) = ' '
        end do
        call parse_holdout(holdout, use)
    end if

    nharm = 0
    if (seasonal == 'none') then
        season = cnf_season_none
    else if (seasonal == 'monthly') then
        season = cnf_season_monthly
    else if (seasonal(1:1) == 'h') then
        season = cnf_season_harmonic
        read(seasonal(2:), *) nharm
        if (nharm < 1 .or. nharm > 5) error stop 'harmonics must be 1 to 5 (monthly is the full seasonal)'
    else
        error stop 'seasonal must be none, monthly or hK'
    end if
    mo = cnf_panel_months(pn)
    base = cnf_init(nf, pn%m, season, nharm, mo)
    base%sigma(1:nf) = 0.3_dp
    base%me = 0.01_dp
    base%sseas = sseas
    base%kappa_s = 0.5_dp
    base%sigma_s = 0.05_dp
    base%nvharm = nvharm
    base%vseas = 0

    ! starting mean-reversion speeds: rows = start, columns = kappa_2..kappa_4
    kap(1, :) = [1.0_dp, 6.0_dp, 30.0_dp]
    kap(2, :) = [0.3_dp, 2.5_dp, 15.0_dp]
    kap(3, :) = [3.0_dp, 15.0_dp, 60.0_dp]
    allocate(st(nstart))
    do k = 1, nstart
        st(k) = base
        st(k)%kappa(2:nf) = kap(k, 1:nf - 1)
    end do

    write(output_unit, '(3a)') 'panel ', trim(path)
    write(output_unit, '(a,i0,3a,l1,a,i0)') 'factors ', nf, ', seasonal ', trim(seasonal), ', stochastic seasonal ', &
        sseas, ', seasonal-volatility harmonics ', nvharm
    write(output_unit, '(a,i0,5a)') 'dates ', pn%n, ' (', pn%date(1), ' to ', pn%date(pn%n), ')'
    write(output_unit, '(a,i0,a,i0,a)') 'tenors ', pn%m, ', held out ', count(.not. use), ''
    call cnf_fit(pn, st, use, res)
    call report(res)
    if (nfc > 0) call forecast(res%p, nfc)
    if (nopt >= 0) call options(res%p, nopt)
    if (len_trim(states_path) > 0) call write_states(res%p, trim(states_path))

contains

    subroutine parse_holdout(s, use)
        character(len=*), intent(in) :: s
        logical, intent(inout) :: use(:)
        integer :: vals(64), nv, io, jj

        nv = 0
        do jj = 1, 64
            read(s, *, iostat=io) vals(1:jj)
            if (io /= 0) exit
            nv = jj
        end do
        do jj = 1, nv
            if (vals(jj) < 1 .or. vals(jj) > size(use)) error stop 'holdout column out of range'
            use(vals(jj)) = .false.
        end do
        if (count(use) < 1) error stop 'every tenor held out'
    end subroutine parse_holdout

    subroutine report(res)
        type(cnf_result), intent(in) :: res
        real(dp) :: ll(pn%n), pe(pn%n, pn%m), inn(pn%n, pn%m), mt, me_, rm, ri, sv(12), vol
        integer :: jj, cnt, kf, a, b
        logical :: good
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', &
            'Sep', 'Oct', 'Nov', 'Dec']

        kf = count(res%free)
        write(output_unit, '(a,i0,a,l1)') 'BFGS iterations ', res%iterations, ', converged ', res%converged
        write(output_unit, '(a,f14.3,a,i0,a,i0)') 'log-likelihood ', res%loglik, '   parameters ', kf, &
            '   prices ', res%nvalues
        write(output_unit, '(a,f14.3,a,f14.3)') 'AIC ', -2*res%loglik + 2*kf, '   BIC ', &
            -2*res%loglik + kf*log(real(res%nvalues, dp))
        write(output_unit, '(a)') 'parameter     estimate    se(sandwich)  se(Hessian)'
        do jj = 1, size(res%value)
            if (.not. res%free(jj)) cycle
            write(output_unit, '(a10,3f13.5)') res%names(jj), res%value(jj), res%se(jj), res%se_naive(jj)
        end do
        do jj = 2, res%p%n
            write(output_unit, '(a,i0,a,f9.3,a)') 'half-life of factor ', jj, ': ', log(2.0_dp)/res%p%kappa(jj), &
                ' years'
        end do
        if (res%p%sseas) write(output_unit, '(a,f9.3,a,f7.2,a)') 'stochastic seasonal: half-life ', &
            log(2.0_dp)/res%p%kappa_s, ' years, stationary s.d. of each of y_c, y_s ', &
            100*res%p%sigma_s/sqrt(2*res%p%kappa_s), '%'
        if (res%p%season /= cnf_season_none) then
            sv = cnf_month_values(res%p)
            write(output_unit, '(a)') 'seasonal by delivery month, % (exp(s) - 1):'
            write(output_unit, '(12(1x,a7))') (mon(jj), jj = 1, 12)
            write(output_unit, '(12f8.2)') (100*(exp(sv(jj)) - 1), jj = 1, 12)
        end if
        if (res%p%nvharm > 0) call vol_by_month(res%p)
        call cnf_filter(res%p, pn, use, ll, good, perr=pe, innov=inn)
        write(output_unit, '(a)') 'vol(lnF) is the year average'
        write(output_unit, '(a)') 'tenor  mean_tau  vol(lnF)%   me(%)   error mean(%)  rmse(%)  one-step rmse(%)'
        do jj = 1, pn%m
            cnt = count(.not. ieee_is_nan(pe(2:, jj)))
            mt = sum(pn%tau(2:, jj), mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1)
            me_ = sum(pe(2:, jj), mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1)
            rm = sqrt(sum(pe(2:, jj)**2, mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1))
            ri = sqrt(sum(inn(2:, jj)**2, mask=.not. ieee_is_nan(inn(2:, jj)))/max(cnt, 1))
            vol = 0
            do a = 1, res%p%n
                do b = 1, res%p%n
                    vol = vol + res%p%sigma(a)*res%p%sigma(b)*res%p%corr(a, b) &
                        *exp(-(res%p%kappa(a) + res%p%kappa(b))*mt)
                end do
            end do
            if (use(jj)) then
                write(output_unit, '(i5,f10.3,f10.2,f9.3,f14.3,f10.3,f13.3)') jj, mt, 100*sqrt(vol), &
                    100*res%p%me(jj), 100*me_, 100*rm, 100*ri
            else
                write(output_unit, '(i5,f10.3,f10.2,a9,f14.3,f10.3,a)') jj, mt, 100*sqrt(vol), '  held', 100*me_, &
                    100*rm, '    out of sample'
            end if
        end do
    end subroutine report

    ! model volatility factor sqrt(v) at mid-month against the sample
    ! volatility of weekly changes of the first contract in that month (weeks
    ! without a roll, annualized by the actual gap), relative to the whole sample
    subroutine vol_by_month(p)
        type(cnf_params), intent(in) :: p
        real(dp) :: ss(12), sall, r, dt, m(12), rel(12)
        integer :: nn(12), nall, ii, mo_
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', &
            'Sep', 'Oct', 'Nov', 'Dec']

        ss = 0
        nn = 0
        sall = 0
        nall = 0
        do ii = 2, pn%n
            if (ieee_is_nan(pn%y(ii, 1)) .or. ieee_is_nan(pn%y(ii - 1, 1))) cycle
            if (abs(pn%tdel(ii, 1) - pn%tdel(ii - 1, 1)) > 1.0e-6_dp) cycle
            dt = pn%t(ii) - pn%t(ii - 1)
            r = (pn%y(ii, 1) - pn%y(ii - 1, 1))**2/dt
            mo_ = min(12, int(modulo(0.5_dp*(pn%t(ii) + pn%t(ii - 1)), 1.0_dp)*12) + 1)
            ss(mo_) = ss(mo_) + r
            nn(mo_) = nn(mo_) + 1
            sall = sall + r
            nall = nall + 1
        end do
        do ii = 1, 12
            m(ii) = cnf_vol_factor(p, (ii - 0.5_dp)/12)
            rel(ii) = 0
            if (nn(ii) > 0 .and. sall > 0) rel(ii) = sqrt((ss(ii)/nn(ii))/(sall/nall))
        end do
        write(output_unit, '(a)') 'volatility by calendar month relative to the year average:'
        write(output_unit, '(a8,12(1x,a6))') '', (mon(ii), ii = 1, 12)
        write(output_unit, '(a8,12f7.3)') 'model', m
        write(output_unit, '(a8,12f7.3)') 'F1 data', rel
    end subroutine vol_by_month

    subroutine forecast(p, weeks)
        type(cnf_params), intent(in) :: p
        integer, intent(in) :: weeks
        real(dp) :: ll(pn%n), stt(cnf_max_states, pn%n), pc(cnf_max_states, cnf_max_states, pn%n), h, mean, sd
        integer :: jj, n
        logical :: good

        stt = 0
        pc = 0
        call cnf_filter(p, pn, use, ll, good, state=stt, pcov=pc)
        n = pn%n
        h = weeks/52.0_dp
        write(output_unit, '(a,i0,3a)') 'forecast ', weeks, ' weeks ahead from ', pn%date(n), &
            ' (median and 90% interval of each contract''s price)'
        write(output_unit, '(a)') 'tenor     tau    t_del      price     median      lower      upper'
        do jj = 1, pn%m
            if (ieee_is_nan(pn%y(n, jj))) cycle
            call cnf_forecast(p, stt(:, n), pc(:, :, n), pn%t(n), h, pn%tau(n, jj), pn%tdel(n, jj), mean, sd)
            if (ieee_is_nan(mean)) then
                write(output_unit, '(i5,f8.3,f9.3,f11.4,a)') jj, pn%tau(n, jj), pn%tdel(n, jj), exp(pn%y(n, jj)), &
                    '   expires before the horizon'
            else
                write(output_unit, '(i5,f8.3,f9.3,4f11.4)') jj, pn%tau(n, jj), pn%tdel(n, jj), exp(pn%y(n, jj)), &
                    exp(mean), exp(mean - 1.645_dp*sd), exp(mean + 1.645_dp*sd)
            end if
        end do
    end subroutine forecast

    subroutine options(p, lead)
        type(cnf_params), intent(in) :: p
        integer, intent(in) :: lead
        real(dp) :: ll(pn%n), stt(cnf_max_states, pn%n), t, te, tf, f, df, r, vol, price, t0, ks
        type(cno_spread_result) :: sr
        integer :: jj, n, mo_
        logical :: good
        character(len=3), parameter :: mon(12) = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', &
            'Sep', 'Oct', 'Nov', 'Dec']

        stt = 0
        call cnf_filter(p, pn, use, ll, good, state=stt)
        n = pn%n
        t = pn%t(n)
        r = pn%r(n)
        if (r /= r) r = 0
        write(output_unit, '(a,i0,3a)') 'at-the-money options expiring ', lead, &
            ' days before each contract''s last trade, from ', pn%date(n), ' (futures price as strike):'
        write(output_unit, '(a)') 'tenor   t_del   expiry(y)   futures   impl.vol(%)     call'
        do jj = 1, pn%m
            if (ieee_is_nan(pn%y(n, jj))) cycle
            tf = t + pn%tau(n, jj)
            te = tf - lead/365.0_dp
            if (te <= t) cycle
            f = exp(pn%y(n, jj))
            df = exp(-r*(te - t))
            vol = cno_implied_vol(p, t, te, tf, pn%tdel(n, jj))
            price = cno_option(p, stt(:, n), t, te, tf, pn%tdel(n, jj), qf_call, f, df, fut=f)
            write(output_unit, '(i5,f9.3,f11.3,f11.4,f12.2,f11.4)') jj, pn%tdel(n, jj), te - t, f, 100*vol, price
        end do
        if (pn%m >= 3 .and. .not. ieee_is_nan(pn%y(n, 2))) then
            write(output_unit, '(a)') 'calendar-spread calls on F_2 - F_j at the current spread, expiring ' &
                //'with contract 2''s options:'
            write(output_unit, '(a)') '    j   t_del_2   t_del_j    strike      price       Kirk   correlation'
            tf = t + pn%tau(n, 2)
            te = tf - lead/365.0_dp
            do jj = 3, pn%m
                if (ieee_is_nan(pn%y(n, jj)) .or. te <= t) cycle
                ks = exp(pn%y(n, 2)) - exp(pn%y(n, jj))
                sr = cno_spread(p, stt(:, n), t, te, tf, pn%tdel(n, 2), t + pn%tau(n, jj), pn%tdel(n, jj), qf_call, &
                    ks, exp(-r*(te - t)), 1.0_dp, 1.0_dp, fut1=exp(pn%y(n, 2)), fut2=exp(pn%y(n, jj)))
                write(output_unit, '(i5,2f10.3,3f11.4,f12.4)') jj, pn%tdel(n, 2), pn%tdel(n, jj), ks, sr%price, &
                    sr%kirk, sr%rho
            end do
        end if
        write(output_unit, '(a)') 'model implied volatility (%) of a 3-month option on a contract maturing one ' &
            //'month after expiry, by starting month:'
        write(output_unit, '(12(1x,a6))') (mon(mo_), mo_ = 1, 12)
        t0 = real(floor(t), dp) + 1
        write(output_unit, '(12f7.2)') (100*cno_implied_vol(p, t0 + (mo_ - 0.5_dp)/12, t0 + (mo_ - 0.5_dp)/12 &
            + 0.25_dp, t0 + (mo_ - 0.5_dp)/12 + 1/3.0_dp, t0 + (mo_ - 0.5_dp)/12 + 1/3.0_dp + 0.04_dp), mo_ = 1, 12)
    end subroutine options

    subroutine write_states(p, out)
        type(cnf_params), intent(in) :: p
        character(len=*), intent(in) :: out
        real(dp) :: ll(pn%n), stt(cnf_max_states, pn%n), yc, ys
        integer :: u, jj, jj2
        logical :: good

        stt = 0
        call cnf_filter(p, pn, use, ll, good, state=stt)
        open(newunit=u, file=out, status='replace', action='write')
        write(u, '(a)') 'date,x1,x2,x3,x4,y_c,y_s,spot'
        do jj = 1, pn%n
            yc = 0
            ys = 0
            if (p%sseas) then
                yc = stt(p%n + 1, jj)
                ys = stt(p%n + 2, jj)
            end if
            write(u, '(a,6(",",f12.6),",",f12.4)') pn%date(jj), stt(1:4, jj)*merge(1, 0, [(jj2 <= p%n, &
                jj2 = 1, 4)]), yc, ys, exp(sum(stt(1:p%n, jj)) + cnf_seasonal(p, pn%t(jj)) &
                + yc*cos(6.283185307179586_dp*pn%t(jj)) + ys*sin(6.283185307179586_dp*pn%t(jj)))
        end do
        close(u)
        write(output_unit, '(2a)') 'wrote ', out
    end subroutine write_states
end program commodity_nf_fit
