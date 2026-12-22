! Joint SPX + VIX calibration diagnostic, Heston (default), 3/2 (argument
! three_halves), 4/2 (argument four_two), Heston with jumps in the variance
! (argument svvj) or with correlated jumps in variance and price (argument
! svcj), or Schobel-Zhu (argument schobel_zhu: start/lower/upper give sigma0
! kappa theta nu rho), or quintic OU (argument quintic: nine values rho H eps
! a0 a3 a5 xi0 xi_inf xi_kappa, with a1 = 1), or two-factor Bergomi (argument
! bergomi2f: ten values nu theta k1 k2 rho12 rho_s1 rho_s2 xi0 xi_inf xi_kappa),
! or Guyon-Lekeufack path-dependent volatility (argument pdv: eleven values
! beta0 beta1 beta2 lambda10 lambda11 theta1 lambda20 lambda21 theta2 r1 r2,
! with the time-0 state flat: R1,0 = R1,1 = r1, R2,0 = R2,1 = r2), or
! quadratic rough Heston (argument qrheston: seven values rho alpha lambda
! theta a b c, with z0 = 0 and 12 factors), or rough Bergomi (argument
! rbergomi: six values rho H eta xi0 xi_inf xi_kappa, 12 factors), or lifted
! rough Heston (argument lheston: six values rho H nu lambda theta v0, 12
! factors; Fourier pricing, no Monte Carlo), or Gatheral's double-mean-
! reverting model (argument dmr: twelve values v0 vp0 kappa1 kappa2 theta
! eta1 eta2 alpha beta rho1 rho2 rho12; a value with lower = upper is held),
! or Cont-Kokholm (argument ck: eleven values xi0 xi_inf xi_kappa sigma_z k
! lambda_j eta_j rho lambda_s mu_s delta_s, held the same way), or GARCH
! under the pricing measure on a daily grid (argument nagarch or hn: seven
! values h1 omega alpha beta asym nig_alpha nig_beta, h1 the first day's
! variance in daily units, asym the risk-neutral NAGARCH theta or
! Heston-Nandi gamma, nig_alpha = 0 for normal shocks; held the same way;
! argument rg, log-linear Realized GARCH: eight values h1 omega tau2 beta
! tau1 nig_alpha nig_beta eta, with log h' = omega + beta log h + tau1 z +
! tau2 (z^2 - 1) + eta u).
! In pdv mode, optional lines after weights set the time-0 state instead of
! the flat (r1, r2): "state R10 R11 R20 R21", or "history prices.csv column",
! which runs the daily PDV filter (pdv_with_history, dt = 1/252) over the log
! returns of that column with the start line's kernel speeds. The state is
! then held; hold the lambdas too (lower = upper, say from pdv_history_fit),
! as the state depends on them.
! For the Monte Carlo models (quintic, bergomi2f, pdv, qrheston, rbergomi, dmr, ck, nagarch, hn, rg) a
! second argument sets the number of paths (default 32768): fewer paths make
! the fit faster and its prices noisier (the noise is fixed, not random, as
! the random numbers are).
! Input:
!   spx n           then per slice: spot maturity rate dividend_yield nstrikes,
!                   rows: side(1 call, -1 put) strike premium
!   vix_futures n   then n rows: maturity price
!   vix_options n   then per slice: maturity rate futures nstrikes,
!                   rows: side strike premium
!   start v0 kappa theta sigma rho      (3/2: epsilon in place of sigma;
!   lower v0 kappa theta sigma rho       4/2: then a b, seven values, and
!                                        any number of start lines: the fit
!                                        keeps the best; svvj: then lambda
!                                        eta, seven values; svcj: then also
!                                        mu_j rho_j delta_j, ten values, fitted
!                                        in stages Heston -> SVVJ -> SVCJ;
!                                        further start lines add price-jump
!                                        starts, from their last three values)
!   upper v0 kappa theta sigma rho
!   weights spx futures options
! Fits SPX alone (weights 1 0 0) and with the given weights, then prints both
! fits and every instrument's market and model values.
program vix_joint_fit
    use iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp, iv_result
    use qf_heston, only: heston_parameters, heston_result, heston_price
    use qf_heston_calibration, only: heston_price_slice
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_vix_options, only: vix_option_implied_vol
    use qf_three_halves, only: three_halves_parameters, three_halves_result, three_halves_price_strip, &
        three_halves_vix_future_result, three_halves_vix_future, three_halves_vix_option_result, &
        three_halves_vix_option_strip
    use qf_four_two, only: four_two_parameters, four_two_result, four_two_price_strip, four_two_vix_future_result, &
        four_two_vix_future, four_two_vix_option_result, four_two_vix_option_strip
    use qf_svvj, only: svvj_parameters, svvj_result, svvj_price_strip, svvj_vix_future_result, svvj_vix_future, &
        svvj_vix_option_result, svvj_vix_option_strip
    use qf_schobel_zhu, only: sz_parameters, sz_result, sz_price_strip, sz_vix_result, sz_vix_future, &
        sz_vix_option_strip
    use qf_quintic_ou, only: quintic_parameters, quintic_result, quintic_price_strip, quintic_vix_result, &
        quintic_vix_future, quintic_vix_option_strip
    use qf_vix_joint, only: quintic_joint_fit_result, fit_quintic_spx_vix
    use qf_bergomi2f, only: bergomi2f_parameters, bergomi2f_result, bergomi2f_price_strip, bergomi2f_vix_result, &
        bergomi2f_vix_future, bergomi2f_vix_option_strip
    use qf_vix_joint, only: bergomi2f_joint_fit_result, fit_bergomi2f_spx_vix
    use qf_pdv, only: pdv_parameters, pdv_result, pdv_price_strip, pdv_vix_result, pdv_vix_future, &
        pdv_vix_option_strip, pdv_with_history
    use qf_vix_joint, only: pdv_joint_fit_result, fit_pdv_spx_vix
    use qf_qrheston, only: qrh_parameters, qrh_result, qrh_price_strip, qrh_vix_result, qrh_vix_future, &
        qrh_vix_option_strip
    use qf_vix_joint, only: qrh_joint_fit_result, fit_qrh_spx_vix
    use qf_rbergomi, only: rbergomi_parameters, rbergomi_result, rbergomi_price_strip, rbergomi_vix_result, &
        rbergomi_vix_future, rbergomi_vix_option_strip
    use qf_vix_joint, only: rbergomi_joint_fit_result, fit_rbergomi_spx_vix
    use qf_lifted_heston, only: lrh_parameters, lrh_result, lrh_price_strip, lrh_vix_result, lrh_vix_future, &
        lrh_vix_option_strip
    use qf_vix_joint, only: lrh_joint_fit_result, fit_lrh_spx_vix
    use qf_dmr, only: dmr_parameters, dmr_result, dmr_price_strip, dmr_vix_result, dmr_vix_future, &
        dmr_vix_option_strip
    use qf_vix_joint, only: dmr_joint_fit_result, fit_dmr_spx_vix
    use qf_garch_options, only: garch_q_parameters, garch_q_result, garch_q_vix_result, garch_q_price_strip, &
        garch_q_vix_future, garch_q_vix_option_strip, garch_q_model, garch_nagarch, garch_hn, garch_rg
    use qf_vix_joint, only: garch_joint_fit_result, fit_garch_spx_vix
    use qf_cont_kokholm, only: ck_parameters, ck_result, ck_price_strip, ck_vix_result, ck_vix_future, &
        ck_vix_option_strip
    use qf_vix_joint, only: ck_joint_fit_result, fit_ck_spx_vix
    use qf_vix_joint, only: sz_joint_fit_result, fit_sz_spx_vix, vix_option_slice, vix_joint_fit_result, fit_heston_spx_vix, &
        three_halves_joint_fit_result, fit_three_halves_spx_vix, four_two_joint_fit_result, fit_four_two_spx_vix, &
        svvj_joint_fit_result, fit_svvj_spx_vix, svcj_staged_result, fit_svcj_staged
    implicit none
    type(heston_price_slice), allocatable :: spx(:)
    type(vix_option_slice), allocatable :: vix(:)
    real(dp), allocatable :: fut_t(:), fut_p(:)
    real(dp) :: start(12), lower(12), upper(12), fitted(12,2), blocks(3,2), starts(12,20)
    type(vix_joint_fit_result) :: hfit
    type(three_halves_joint_fit_result) :: tfit
    type(four_two_joint_fit_result) :: ffit
    type(svvj_joint_fit_result) :: sfit
    type(sz_joint_fit_result) :: zfit
    type(quintic_joint_fit_result) :: qfit
    type(bergomi2f_joint_fit_result) :: bfit
    type(pdv_joint_fit_result) :: pfit
    type(qrh_joint_fit_result) :: rfit
    type(rbergomi_joint_fit_result) :: gfit
    type(lrh_joint_fit_result) :: lfit
    type(dmr_joint_fit_result) :: dfit
    type(ck_joint_fit_result) :: cfit
    type(garch_joint_fit_result) :: wfit
    integer :: gkind
    real(dp) :: ck_ref(2)
    type(svcj_staged_result) :: staged(2)
    integer :: fit_status(2), fit_iterations(2), npar, nstart, fit_start(2)
    character(len=2000) :: line
    logical :: fit_bound(2), three_halves, four_two, svvj, svcj, sz, quintic, bergomi, pdv, qrh, rberg, lrh, dmr, ck, garch
    real(dp) :: weights(3), pstate(4)
    logical :: have_state
    character(len=1024) :: hfile, hcol
    character(len=16) :: word, mode
    integer :: n, m, i, j, io, k, npaths

    call header('spx', n)
    allocate(spx(n))
    do i = 1, n
        read(input_unit, *, iostat=io) spx(i)%spot, spx(i)%maturity, spx(i)%rate, spx(i)%dividend_yield, m
        if (io /= 0 .or. m < 1 .or. m > 100000) error stop 'expected: spot maturity rate dividend_yield nstrikes'
        allocate(spx(i)%side(m), spx(i)%strike(m), spx(i)%price(m))
        do j = 1, m
            read(input_unit, *, iostat=io) spx(i)%side(j), spx(i)%strike(j), spx(i)%price(j)
            if (io /= 0) error stop 'expected: side strike premium'
        end do
    end do
    call header('vix_futures', n)
    allocate(fut_t(n), fut_p(n))
    do i = 1, n
        read(input_unit, *, iostat=io) fut_t(i), fut_p(i)
        if (io /= 0) error stop 'expected: maturity price'
    end do
    call header('vix_options', n)
    allocate(vix(n))
    do i = 1, n
        read(input_unit, *, iostat=io) vix(i)%maturity, vix(i)%rate, vix(i)%futures, m
        if (io /= 0 .or. m < 1 .or. m > 100000) error stop 'expected: maturity rate futures nstrikes'
        allocate(vix(i)%side(m), vix(i)%strike(m), vix(i)%price(m))
        do j = 1, m
            read(input_unit, *, iostat=io) vix(i)%side(j), vix(i)%strike(j), vix(i)%price(j)
            if (io /= 0) error stop 'expected: side strike premium'
        end do
    end do
    mode = 'heston'
    if (command_argument_count() >= 1) call get_command_argument(1, mode)
    if (mode /= 'heston' .and. mode /= 'three_halves' .and. mode /= 'four_two' .and. mode /= 'svvj' .and. &
        mode /= 'svcj' .and. mode /= 'schobel_zhu' .and. mode /= 'quintic' .and. mode /= 'bergomi2f' .and. &
        mode /= 'pdv' .and. mode /= 'qrheston' .and. mode /= 'rbergomi' .and. mode /= 'lheston' .and. &
        mode /= 'dmr' .and. mode /= 'ck' .and. mode /= 'nagarch' .and. mode /= 'hn' .and. mode /= 'rg') &
        error stop 'usage: vix_joint_fit [heston|three_halves|four_two|svvj|svcj|schobel_zhu|quintic|bergomi2f|pdv|' &
        //'qrheston|rbergomi|lheston|dmr|ck|nagarch|hn|rg] [paths] < input'
    qrh = mode == 'qrheston'
    rberg = mode == 'rbergomi'
    lrh = mode == 'lheston'
    dmr = mode == 'dmr'
    ck = mode == 'ck'
    garch = mode == 'nagarch' .or. mode == 'hn' .or. mode == 'rg'
    gkind = merge(garch_hn, garch_nagarch, mode == 'hn')
    if (mode == 'rg') gkind = garch_rg
    npaths = 32768
    if (command_argument_count() >= 2) then
        call get_command_argument(2, word)
        read(word, *, iostat=io) npaths
        if (io /= 0 .or. npaths < 16) error stop 'paths: an integer, at least 16'
    end if
    bergomi = mode == 'bergomi2f'
    pdv = mode == 'pdv'
    quintic = mode == 'quintic'
    three_halves = mode == 'three_halves'
    sz = mode == 'schobel_zhu'
    four_two = mode == 'four_two'
    svcj = mode == 'svcj'
    svvj = mode == 'svvj' .or. svcj          ! svcj uses the svvj pricers
    npar = merge(7, 5, four_two .or. svvj)
    if (svcj) npar = 10
    if (quintic) npar = 9
    if (bergomi) npar = 10
    if (pdv) npar = 11
    if (qrh) npar = 7
    if (rberg .or. lrh) npar = 6
    if (dmr) npar = 12
    if (ck) npar = 11
    if (garch) npar = merge(8, 7, mode == 'rg')
    start = 0
    lower = 0
    upper = 0
    fitted = 0
    nstart = 0
    starts = 0
    do
        read(input_unit, '(a)', iostat=io) line
        if (io /= 0) error stop 'expected: start v0 kappa theta sigma rho [a b]'
        read(line, *, iostat=io) word
        if (word /= 'start') exit
        nstart = nstart + 1
        if (nstart > size(starts, 2)) error stop 'at most 20 start lines'
        read(line, *, iostat=io) word, starts(1:npar,nstart)
        if (io /= 0) error stop 'expected: start v0 kappa theta sigma rho [a b]'
    end do
    if (nstart == 0) error stop 'expected: start v0 kappa theta sigma rho [a b]'
    if (nstart > 1 .and. .not. (four_two .or. svcj)) error stop 'several start lines: four_two and svcj modes only'
    start = starts(:,1)
    read(line, *, iostat=io) word, lower(1:npar)
    if (io /= 0 .or. word /= 'lower') error stop 'expected: lower v0 kappa theta sigma rho [a b]'
    call model_line('upper', upper)
    read(input_unit, *, iostat=io) word, weights
    if (io /= 0 .or. word /= 'weights') error stop 'expected: weights spx futures options'
    have_state = .false.
    do
        read(input_unit, '(a)', iostat=io) line
        if (io /= 0) exit
        read(line, *, iostat=io) word
        if (io /= 0) cycle
        if (word == 'state') then
            if (.not. pdv) error stop 'state: pdv mode only'
            read(line, *, iostat=io) word, pstate
            if (io /= 0) error stop 'expected: state R10 R11 R20 R21'
            have_state = .true.
        else if (word == 'history') then
            if (.not. pdv) error stop 'history: pdv mode only'
            read(line, *, iostat=io) word, hfile, hcol
            if (io /= 0) error stop 'expected: history prices.csv column'
            call history_state(trim(hfile), trim(hcol))
            have_state = .true.
        end if
    end do
    if (have_state) then
        write(*, '(a,4es13.5)') 'pdv time-0 state R10 R11 R20 R21:', pstate
        if (any(lower(4:5) /= upper(4:5)) .or. any(lower(7:8) /= upper(7:8))) write(*, '(a)') &
            'warning: the state is held while the lambdas move; hold them (lower = upper) for consistency'
    end if

    fit_start = 1
    do k = 1, 2
        if (four_two) then
            ffit = fit_four_two_spx_vix(spx, fut_t, fut_p, vix, fp(start), fp(lower), fp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), &
                more_starts=[(fp(starts(:,i)), i = 2, nstart)])
            fit_start(k) = ffit%start_index
            fitted(1:7,k) = [ffit%model%v0, ffit%model%kappa, ffit%model%theta, ffit%model%sigma, ffit%model%rho, &
                ffit%model%a, ffit%model%b]
            blocks(:,k) = [ffit%spx_rmse, ffit%futures_rmse, ffit%options_rmse]
            fit_status(k) = ffit%status
            fit_iterations(k) = ffit%iterations
            fit_bound(k) = ffit%at_bound
        else if (svvj) then
            if (svcj) then
                staged(k) = fit_svcj_staged(spx, fut_t, fut_p, vix, sp(start), sp(lower), sp(upper), &
                    merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), price_jump_starts=starts(8:10,2:nstart))
                sfit = staged(k)%svcj
                fit_start(k) = staged(k)%svcj_start
            else
                sfit = fit_svvj_spx_vix(spx, fut_t, fut_p, vix, sp(start), sp(lower), sp(upper), &
                    merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1))
            end if
            fitted(1:10,k) = [sfit%model%v0, sfit%model%kappa, sfit%model%theta, sfit%model%sigma, sfit%model%rho, &
                sfit%model%lambda, sfit%model%eta, sfit%model%mu_j, sfit%model%rho_j, sfit%model%delta_j]
            blocks(:,k) = [sfit%spx_rmse, sfit%futures_rmse, sfit%options_rmse]
            fit_status(k) = sfit%status
            fit_iterations(k) = sfit%iterations
            fit_bound(k) = sfit%at_bound
        else if (ck) then
            cfit = fit_ck_spx_vix(spx, fut_t, fut_p, vix, ckp(start), ckp(lower), ckp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            fitted(1:11,k) = [cfit%model%xi0, cfit%model%xi_inf, cfit%model%xi_kappa, cfit%model%sigma_z, &
                cfit%model%k, cfit%model%lambda_j, cfit%model%eta_j, cfit%model%rho, cfit%model%lambda_s, &
                cfit%model%mu_s, cfit%model%delta_s]
            ck_ref(k) = cfit%reference_intensity
            blocks(:,k) = [cfit%spx_rmse, cfit%futures_rmse, cfit%options_rmse]
            fit_status(k) = cfit%status
            fit_iterations(k) = cfit%iterations
            fit_bound(k) = cfit%at_bound
        else if (garch) then
            wfit = fit_garch_spx_vix(spx, fut_t, fut_p, vix, gq(start), gq(lower), gq(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            fitted(1:8,k) = [wfit%model%h1, wfit%model%omega, wfit%model%alpha, wfit%model%beta, wfit%model%asym, &
                wfit%model%nig_alpha, wfit%model%nig_beta, wfit%model%eta]
            blocks(:,k) = [wfit%spx_rmse, wfit%futures_rmse, wfit%options_rmse]
            fit_status(k) = wfit%status
            fit_iterations(k) = wfit%iterations
            fit_bound(k) = wfit%at_bound
        else if (dmr) then
            dfit = fit_dmr_spx_vix(spx, fut_t, fut_p, vix, dm(start), dm(lower), dm(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            fitted(1:12,k) = [dfit%model%v0, dfit%model%vp0, dfit%model%kappa1, dfit%model%kappa2, dfit%model%theta, &
                dfit%model%eta1, dfit%model%eta2, dfit%model%alpha, dfit%model%beta, dfit%model%rho1, &
                dfit%model%rho2, dfit%model%rho12]
            blocks(:,k) = [dfit%spx_rmse, dfit%futures_rmse, dfit%options_rmse]
            fit_status(k) = dfit%status
            fit_iterations(k) = dfit%iterations
            fit_bound(k) = dfit%at_bound
        else if (lrh) then
            lfit = fit_lrh_spx_vix(spx, fut_t, fut_p, vix, lp(start), lp(lower), lp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1))
            fitted(1:6,k) = [lfit%model%rho, lfit%model%h, lfit%model%nu, lfit%model%lambda, lfit%model%theta, &
                lfit%model%v0]
            blocks(:,k) = [lfit%spx_rmse, lfit%futures_rmse, lfit%options_rmse]
            fit_status(k) = lfit%status
            fit_iterations(k) = lfit%iterations
            fit_bound(k) = lfit%at_bound
        else if (rberg) then
            gfit = fit_rbergomi_spx_vix(spx, fut_t, fut_p, vix, gp(start), gp(lower), gp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            fitted(1:6,k) = [gfit%model%rho, gfit%model%h, gfit%model%eta, gfit%model%xi0, gfit%model%xi_inf, &
                gfit%model%xi_kappa]
            blocks(:,k) = [gfit%spx_rmse, gfit%futures_rmse, gfit%options_rmse]
            fit_status(k) = gfit%status
            fit_iterations(k) = gfit%iterations
            fit_bound(k) = gfit%at_bound
        else if (qrh) then
            rfit = fit_qrh_spx_vix(spx, fut_t, fut_p, vix, rp(start), rp(lower), rp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            fitted(1:7,k) = [rfit%model%rho, rfit%model%alpha, rfit%model%lambda, rfit%model%theta, rfit%model%a, &
                rfit%model%b, rfit%model%c]
            blocks(:,k) = [rfit%spx_rmse, rfit%futures_rmse, rfit%options_rmse]
            fit_status(k) = rfit%status
            fit_iterations(k) = rfit%iterations
            fit_bound(k) = rfit%at_bound
        else if (pdv) then
            if (have_state) then
                pfit = fit_pdv_spx_vix(spx, fut_t, fut_p, vix, pp(start), pp(lower), pp(upper), &
                    merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths, state=pstate)
            else
                pfit = fit_pdv_spx_vix(spx, fut_t, fut_p, vix, pp(start), pp(lower), pp(upper), &
                    merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            end if
            fitted(1:11,k) = [pfit%model%beta0, pfit%model%beta1, pfit%model%beta2, pfit%model%lambda10, &
                pfit%model%lambda11, pfit%model%theta1, pfit%model%lambda20, pfit%model%lambda21, pfit%model%theta2, &
                pfit%model%r10, pfit%model%r20]
            blocks(:,k) = [pfit%spx_rmse, pfit%futures_rmse, pfit%options_rmse]
            fit_status(k) = pfit%status
            fit_iterations(k) = pfit%iterations
            fit_bound(k) = pfit%at_bound
        else if (bergomi) then
            bfit = fit_bergomi2f_spx_vix(spx, fut_t, fut_p, vix, bp(start), bp(lower), bp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            fitted(1:10,k) = [bfit%model%nu, bfit%model%theta, bfit%model%k1, bfit%model%k2, bfit%model%rho12, &
                bfit%model%rho_s1, bfit%model%rho_s2, bfit%model%xi0, bfit%model%xi_inf, bfit%model%xi_kappa]
            blocks(:,k) = [bfit%spx_rmse, bfit%futures_rmse, bfit%options_rmse]
            fit_status(k) = bfit%status
            fit_iterations(k) = bfit%iterations
            fit_bound(k) = bfit%at_bound
        else if (quintic) then
            qfit = fit_quintic_spx_vix(spx, fut_t, fut_p, vix, qp(start), qp(lower), qp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1), paths=npaths)
            fitted(1:9,k) = [qfit%model%rho, qfit%model%h, qfit%model%eps, qfit%model%a0, qfit%model%a3, &
                qfit%model%a5, qfit%model%xi0, qfit%model%xi_inf, qfit%model%xi_kappa]
            blocks(:,k) = [qfit%spx_rmse, qfit%futures_rmse, qfit%options_rmse]
            fit_status(k) = qfit%status
            fit_iterations(k) = qfit%iterations
            fit_bound(k) = qfit%at_bound
        else if (sz) then
            zfit = fit_sz_spx_vix(spx, fut_t, fut_p, vix, zp(start), zp(lower), zp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1))
            fitted(1:5,k) = [zfit%model%sigma0, zfit%model%kappa, zfit%model%theta, zfit%model%nu, zfit%model%rho]
            blocks(:,k) = [zfit%spx_rmse, zfit%futures_rmse, zfit%options_rmse]
            fit_status(k) = zfit%status
            fit_iterations(k) = zfit%iterations
            fit_bound(k) = zfit%at_bound
        else if (three_halves) then
            tfit = fit_three_halves_spx_vix(spx, fut_t, fut_p, vix, th(start), th(lower), th(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1))
            fitted(1:5,k) = [tfit%model%v0, tfit%model%kappa, tfit%model%theta, tfit%model%epsilon, tfit%model%rho]
            blocks(:,k) = [tfit%spx_rmse, tfit%futures_rmse, tfit%options_rmse]
            fit_status(k) = tfit%status
            fit_iterations(k) = tfit%iterations
            fit_bound(k) = tfit%at_bound
        else
            hfit = fit_heston_spx_vix(spx, fut_t, fut_p, vix, hp(start), hp(lower), hp(upper), &
                merge([1.0_dp, 0.0_dp, 0.0_dp], weights, k == 1))
            fitted(1:5,k) = [hfit%model%v0, hfit%model%kappa, hfit%model%theta, hfit%model%sigma, hfit%model%rho]
            blocks(:,k) = [hfit%spx_rmse, hfit%futures_rmse, hfit%options_rmse]
            fit_status(k) = hfit%status
            fit_iterations(k) = hfit%iterations
            fit_bound(k) = hfit%at_bound
        end if
    end do

    if (four_two) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,sigma,rho,a,b,spx_rmse,' &
            //'futures_rmse,options_rmse,start'
    else if (svcj) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,sigma,rho,lambda,eta,mu_j,rho_j,' &
            //'delta_j,spx_rmse,futures_rmse,options_rmse,start'
    else if (svvj) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,sigma,rho,lambda,eta,spx_rmse,' &
            //'futures_rmse,options_rmse'
    else if (three_halves) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,epsilon,rho,spx_rmse,futures_rmse,' &
            //'options_rmse'
    else if (ck) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,xi0,xi_inf,xi_kappa,sigma_z,k,lambda_j,eta_j,rho,' &
            //'lambda_s,mu_s,delta_s,spx_rmse,futures_rmse,options_rmse'
    else if (garch .and. gkind == garch_rg) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,h1,omega,tau2,beta,tau1,nig_alpha,nig_beta,eta,' &
            //'spx_rmse,futures_rmse,options_rmse'
    else if (garch) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,h1,omega,alpha,beta,asym,nig_alpha,nig_beta,' &
            //'spx_rmse,futures_rmse,options_rmse'
    else if (dmr) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,vp0,kappa1,kappa2,theta,eta1,eta2,alpha,beta,' &
            //'rho1,rho2,rho12,spx_rmse,futures_rmse,options_rmse'
    else if (lrh) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,rho,H,nu,lambda,theta,v0,spx_rmse,' &
            //'futures_rmse,options_rmse'
    else if (rberg) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,rho,H,eta,xi0,xi_inf,xi_kappa,spx_rmse,' &
            //'futures_rmse,options_rmse'
    else if (qrh) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,rho,alpha,lambda,theta,a,b,c,spx_rmse,' &
            //'futures_rmse,options_rmse'
    else if (pdv) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,beta0,beta1,beta2,lambda10,lambda11,theta1,' &
            //'lambda20,lambda21,theta2,r1,r2,spx_rmse,futures_rmse,options_rmse'
    else if (bergomi) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,nu,theta,k1,k2,rho12,rho_s1,rho_s2,xi0,xi_inf,' &
            //'xi_kappa,spx_rmse,futures_rmse,options_rmse'
    else if (quintic) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,rho,H,eps,a0,a3,a5,xi0,xi_inf,xi_kappa,spx_rmse,' &
            //'futures_rmse,options_rmse'
    else if (sz) then
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,sigma0,kappa,theta,nu,rho,spx_rmse,futures_rmse,' &
            //'options_rmse'
    else
        write(output_unit, '(a)') 'fit,status,iterations,at_bound,v0,kappa,theta,sigma,rho,spx_rmse,futures_rmse,' &
            //'options_rmse'
    end if
    if (svcj) then
        do k = 1, 2
            call stage_rows(trim(merge('spx_only', 'joint   ', k == 1)), staged(k))
        end do
    end if
    call summary('spx_only', 1)
    call summary('joint', 2)
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'market,maturity,side,strike,quote,spx_only,joint,quote_iv,spx_only_iv,joint_iv'
    call instruments()
contains
    subroutine header(name, count)
        character(*), intent(in) :: name
        integer, intent(out) :: count

        read(input_unit, *, iostat=io) word, count
        if (io /= 0 .or. word /= name .or. count < 0 .or. count > 10000) error stop 'expected a section header'
    end subroutine header

    subroutine model_line(name, p)
        character(*), intent(in) :: name
        real(dp), intent(inout) :: p(:)

        read(input_unit, *, iostat=io) word, p(1:npar)
        if (io /= 0 .or. word /= name) error stop 'expected: start/lower/upper v0 kappa theta sigma rho [a b]'
    end subroutine model_line

    pure type(four_two_parameters) function fp(x)
        real(dp), intent(in) :: x(:)

        fp = four_two_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7))
    end function fp

    pure type(svvj_parameters) function sp(x)
        real(dp), intent(in) :: x(10)

        sp = svvj_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10))
    end function sp

    pure type(heston_parameters) function hp(x)
        real(dp), intent(in) :: x(:)

        hp = heston_parameters(x(1), x(2), x(3), x(4), x(5))
    end function hp

    pure type(bergomi2f_parameters) function bp(x)
        real(dp), intent(in) :: x(:)

        bp = bergomi2f_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10))
    end function bp

    pure type(ck_parameters) function ckp(x)
        real(dp), intent(in) :: x(:)

        ckp = ck_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(11))
    end function ckp

    pure type(garch_q_parameters) function gq(x)
        real(dp), intent(in) :: x(:)

        gq = garch_q_model(gkind, x(1:npar))
    end function gq

    pure type(dmr_parameters) function dm(x)
        real(dp), intent(in) :: x(:)

        dm = dmr_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(11), x(12))
    end function dm

    pure type(lrh_parameters) function lp(x)
        real(dp), intent(in) :: x(:)

        lp = lrh_parameters(x(1), x(2), x(3), x(4), x(5), x(6))
    end function lp

    pure type(rbergomi_parameters) function gp(x)
        real(dp), intent(in) :: x(:)

        gp = rbergomi_parameters(x(1), x(2), x(3), x(4), x(5), x(6))
    end function gp

    pure type(qrh_parameters) function rp(x)
        real(dp), intent(in) :: x(:)

        rp = qrh_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), 0.0_dp)
    end function rp

    pure type(pdv_parameters) function pp(x)
        real(dp), intent(in) :: x(:)

        if (have_state) then
            pp = pdv_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), pstate(1), pstate(2), &
                pstate(3), pstate(4))
        else
            pp = pdv_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(10), x(11), x(11))
        end if
    end function pp

    ! The PDV state after the log returns of one column of a price CSV (a
    ! Date column first), with the start line's parameters.
    subroutine history_state(file, column)
        character(*), intent(in) :: file, column
        character(len=4000) :: row
        character(len=64) :: f(64)
        real(dp), allocatable :: px(:)
        real(dp) :: v
        type(pdv_parameters) :: h
        integer :: u, ios, c, nf, j

        open(newunit=u, file=file, status='old', action='read', iostat=ios)
        if (ios /= 0) error stop 'history: cannot open the price file'
        read(u, '(a)') row
        call fields(row, f, nf)
        c = 0
        do j = 1, nf
            if (f(j) == column) c = j
        end do
        if (c == 0) error stop 'history: column not found'
        allocate(px(0))
        do
            read(u, '(a)', iostat=ios) row
            if (ios /= 0) exit
            call fields(row, f, nf)
            if (nf < c) cycle
            read(f(c), *, iostat=ios) v
            if (ios == 0 .and. v > 0) px = [px, v]
        end do
        close(u)
        if (size(px) < 30) error stop 'history: fewer than 30 prices'
        h = pdv_with_history(pp(start), log(px(2:)/px(:size(px)-1)), 1.0_dp/252)
        pstate = [h%r10, h%r11, h%r20, h%r21]
        write(*, '(a,i0,a,a,a,a)') 'pdv state from ', size(px) - 1, ' daily returns of ', column, ' in ', file
    end subroutine history_state

    subroutine fields(row, f, nf)
        character(*), intent(in) :: row
        character(len=64), intent(out) :: f(:)
        integer, intent(out) :: nf
        integer :: i, b

        nf = 0
        b = 1
        f = ''
        do i = 1, len_trim(row) + 1
            if (i > len_trim(row) .or. row(i:i) == ',') then
                if (nf < size(f)) then
                    nf = nf + 1
                    if (i > b) f(nf) = adjustl(row(b:i-1))
                end if
                b = i + 1
            end if
        end do
    end subroutine fields

    pure type(quintic_parameters) function qp(x)
        real(dp), intent(in) :: x(:)

        qp = quintic_parameters(x(1), x(2), x(3), x(4), 1.0_dp, x(5), x(6), x(7), x(8), x(9))
    end function qp

    pure type(sz_parameters) function zp(x)
        real(dp), intent(in) :: x(:)

        zp = sz_parameters(x(1), x(2), x(3), x(4), x(5))
    end function zp

    pure type(three_halves_parameters) function th(x)
        real(dp), intent(in) :: x(:)

        th = three_halves_parameters(x(1), x(2), x(3), x(4), x(5))
    end function th

    subroutine summary(name, kk)
        character(*), intent(in) :: name
        integer, intent(in) :: kk

        if (four_two .or. svcj) then
            write(output_unit, '(a,",",i0,",",i0,",",l1,*(",",es15.7e3,:))', advance='no') name, fit_status(kk), &
                fit_iterations(kk), fit_bound(kk), fitted(1:npar,kk), blocks(:,kk)
            write(output_unit, '(",",i0)') fit_start(kk)
        else
            write(output_unit, '(a,",",i0,",",i0,",",l1,*(",",es15.7e3))') name, fit_status(kk), &
                fit_iterations(kk), fit_bound(kk), fitted(1:npar,kk), blocks(:,kk)
        end if
    end subroutine summary

    ! The Heston and SVVJ stages of a staged SVCJ fit, in the SVCJ columns.
    subroutine stage_rows(name, st)
        character(*), intent(in) :: name
        type(svcj_staged_result), intent(in) :: st
        character(len=*), parameter :: fmt = '(a,",",i0,",",i0,",",l1,13(",",es15.7e3),",")'

        write(output_unit, fmt) name//'_heston', st%heston%status, st%heston%iterations, st%heston%at_bound, &
            st%heston%model%v0, st%heston%model%kappa, st%heston%model%theta, st%heston%model%sigma, &
            st%heston%model%rho, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, st%heston%spx_rmse, &
            st%heston%futures_rmse, st%heston%options_rmse
        write(output_unit, fmt) name//'_svvj', st%svvj%status, st%svvj%iterations, st%svvj%at_bound, &
            st%svvj%model%v0, st%svvj%model%kappa, st%svvj%model%theta, st%svvj%model%sigma, st%svvj%model%rho, &
            st%svvj%model%lambda, st%svvj%model%eta, 0.0_dp, 0.0_dp, 0.0_dp, st%svvj%spx_rmse, &
            st%svvj%futures_rmse, st%svvj%options_rmse
    end subroutine stage_rows

    subroutine instruments()
        type(heston_result), allocatable :: h(:)
        type(three_halves_result), allocatable :: t(:)
        type(four_two_result), allocatable :: f(:)
        type(svvj_result), allocatable :: sv(:)
        type(heston_vix_future_result) :: hf
        type(three_halves_vix_future_result) :: tf
        type(four_two_vix_future_result) :: ff
        type(svvj_vix_future_result) :: sf
        type(heston_vix_option_result), allocatable :: ho(:)
        type(three_halves_vix_option_result), allocatable :: to(:)
        type(four_two_vix_option_result), allocatable :: fo(:)
        type(svvj_vix_option_result), allocatable :: so(:)
        type(sz_result), allocatable :: zr(:)
        type(sz_vix_result), allocatable :: zo(:)
        type(sz_vix_result) :: zf
        type(quintic_result), allocatable :: qr(:)
        type(quintic_vix_result), allocatable :: qo(:)
        type(quintic_vix_result) :: qf
        type(bergomi2f_result), allocatable :: br(:)
        type(bergomi2f_vix_result), allocatable :: bo(:)
        type(bergomi2f_vix_result) :: bf
        type(pdv_result), allocatable :: pr(:)
        type(pdv_vix_result), allocatable :: po(:)
        type(pdv_vix_result) :: pf
        type(qrh_result), allocatable :: rr(:)
        type(qrh_vix_result), allocatable :: ro(:)
        type(qrh_vix_result) :: rf
        type(rbergomi_result), allocatable :: gr(:)
        type(rbergomi_vix_result), allocatable :: go(:)
        type(rbergomi_vix_result) :: gf
        type(lrh_result), allocatable :: lr(:)
        type(lrh_vix_result), allocatable :: lo(:)
        type(lrh_vix_result) :: lf
        type(dmr_result), allocatable :: dr(:)
        type(dmr_vix_result), allocatable :: dvo(:)
        type(dmr_vix_result) :: dvf
        type(ck_result), allocatable :: cr(:)
        type(garch_q_result), allocatable :: wr(:)
        type(garch_q_vix_result), allocatable :: wo(:)
        type(garch_q_vix_result) :: wf
        type(ck_vix_result), allocatable :: cvo(:)
        type(ck_vix_result) :: cvf
        real(dp), allocatable :: price(:,:), futures(:,:)
        real(dp) :: fprice(2)
        type(iv_result) :: iv(3)
        integer :: kk, calls

        do i = 1, size(spx)
            m = size(spx(i)%strike)
            allocate(price(m, 2), h(m), t(m), f(m), sv(m), zr(m), qr(m), br(m), pr(m), rr(m), gr(m), lr(m), dr(m), cr(m), wr(m))
            do kk = 1, 2
                if (four_two) then
                    call four_two_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, fp(fitted(:,kk)), f, calls)
                    price(:,kk) = f%price
                else if (svvj) then
                    call svvj_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, sp(fitted(:,kk)), sv, calls)
                    price(:,kk) = sv%price
                else if (ck) then
                    call ck_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, ckp(fitted(:,kk)), cr, npaths, &
                        reference_intensity=ck_ref(kk))
                    price(:,kk) = cr%price
                else if (garch) then
                    call garch_q_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, gq(fitted(:,kk)), wr, npaths)
                    price(:,kk) = wr%price
                else if (dmr) then
                    call dmr_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, dm(fitted(:,kk)), dr, npaths)
                    price(:,kk) = dr%price
                else if (lrh) then
                    call lrh_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, lp(fitted(:,kk)), lr)
                    price(:,kk) = lr%price
                else if (rberg) then
                    call rbergomi_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, gp(fitted(:,kk)), gr, npaths)
                    price(:,kk) = gr%price
                else if (qrh) then
                    call qrh_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, rp(fitted(:,kk)), rr, npaths)
                    price(:,kk) = rr%price
                else if (pdv) then
                    call pdv_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, pp(fitted(:,kk)), pr, npaths)
                    price(:,kk) = pr%price
                else if (bergomi) then
                    call bergomi2f_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, bp(fitted(:,kk)), br, npaths)
                    price(:,kk) = br%price
                else if (quintic) then
                    call quintic_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, qp(fitted(:,kk)), qr, npaths)
                    price(:,kk) = qr%price
                else if (sz) then
                    call sz_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, zp(fitted(:,kk)), zr, calls)
                    price(:,kk) = zr%price
                else if (three_halves) then
                    call three_halves_price_strip(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, &
                        spx(i)%rate, spx(i)%dividend_yield, th(fitted(:,kk)), t, calls)
                    price(:,kk) = t%price
                else
                    h = heston_price(spx(i)%side, spx(i)%spot, spx(i)%strike, spx(i)%maturity, spx(i)%rate, &
                        spx(i)%dividend_yield, hp(fitted(:,kk)))
                    price(:,kk) = h%price
                end if
            end do
            do j = 1, m
                write(output_unit, '(a,",",es15.7e3,",",i0,4(",",es15.7e3),",,,")') 'spx', spx(i)%maturity, &
                    spx(i)%side(j), spx(i)%strike(j), spx(i)%price(j), price(j,:)
            end do
            deallocate(price, h, t, f, sv, zr, qr, br, pr, rr, gr, lr, dr, cr, wr)
        end do
        do i = 1, size(fut_t)
            do kk = 1, 2
                if (four_two) then
                    ff = four_two_vix_future(fp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = ff%price
                else if (svvj) then
                    sf = svvj_vix_future(sp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = sf%price
                else if (ck) then
                    cvf = ck_vix_future(ckp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = cvf%future
                else if (garch) then
                    wf = garch_q_vix_future(gq(fitted(:,kk)), fut_t(i), paths=npaths)
                    fprice(kk) = wf%future
                else if (dmr) then
                    dvf = dmr_vix_future(dm(fitted(:,kk)), fut_t(i), paths=npaths)
                    fprice(kk) = dvf%future
                else if (lrh) then
                    lf = lrh_vix_future(lp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = lf%future
                else if (rberg) then
                    gf = rbergomi_vix_future(gp(fitted(:,kk)), fut_t(i), paths=npaths)
                    fprice(kk) = gf%future
                else if (qrh) then
                    rf = qrh_vix_future(rp(fitted(:,kk)), fut_t(i), paths=npaths)
                    fprice(kk) = rf%future
                else if (pdv) then
                    pf = pdv_vix_future(pp(fitted(:,kk)), fut_t(i), paths=npaths)
                    fprice(kk) = pf%future
                else if (bergomi) then
                    bf = bergomi2f_vix_future(bp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = bf%future
                else if (quintic) then
                    qf = quintic_vix_future(qp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = qf%future
                else if (sz) then
                    zf = sz_vix_future(zp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = zf%future
                else if (three_halves) then
                    tf = three_halves_vix_future(th(fitted(:,kk)), fut_t(i))
                    fprice(kk) = tf%price
                else
                    hf = heston_vix_future(hp(fitted(:,kk)), fut_t(i))
                    fprice(kk) = hf%price
                end if
            end do
            write(output_unit, '(a,",",es15.7e3,",,,",es15.7e3,2(",",es15.7e3),",,,")') 'vix_future', fut_t(i), &
                fut_p(i), fprice
        end do
        do i = 1, size(vix)
            m = size(vix(i)%strike)
            allocate(price(m, 2), futures(m, 2), ho(m), to(m), fo(m), so(m), zo(m), qo(m), bo(m), po(m), ro(m), go(m), &
                lo(m), dvo(m), cvo(m), wo(m))
            do kk = 1, 2
                if (four_two) then
                    call four_two_vix_option_strip(vix(i)%side, fp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, fo)
                    price(:,kk) = fo%price
                    futures(:,kk) = fo%futures
                else if (svvj) then
                    call svvj_vix_option_strip(vix(i)%side, sp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, so)
                    price(:,kk) = so%price
                    futures(:,kk) = so%futures
                else if (ck) then
                    call ck_vix_option_strip(vix(i)%side, ckp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, cvo)
                    price(:,kk) = cvo%price
                    futures(:,kk) = cvo%future
                else if (garch) then
                    call garch_q_vix_option_strip(vix(i)%side, gq(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, wo, paths=npaths)
                    price(:,kk) = wo%price
                    futures(:,kk) = wo%future
                else if (dmr) then
                    call dmr_vix_option_strip(vix(i)%side, dm(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, dvo, paths=npaths)
                    price(:,kk) = dvo%price
                    futures(:,kk) = dvo%future
                else if (lrh) then
                    call lrh_vix_option_strip(vix(i)%side, lp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, lo)
                    price(:,kk) = lo%price
                    futures(:,kk) = lo%future
                else if (rberg) then
                    call rbergomi_vix_option_strip(vix(i)%side, gp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, go, paths=npaths)
                    price(:,kk) = go%price
                    futures(:,kk) = go%future
                else if (qrh) then
                    call qrh_vix_option_strip(vix(i)%side, rp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, ro, paths=npaths)
                    price(:,kk) = ro%price
                    futures(:,kk) = ro%future
                else if (pdv) then
                    call pdv_vix_option_strip(vix(i)%side, pp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, po, paths=npaths)
                    price(:,kk) = po%price
                    futures(:,kk) = po%future
                else if (bergomi) then
                    call bergomi2f_vix_option_strip(vix(i)%side, bp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, bo)
                    price(:,kk) = bo%price
                    futures(:,kk) = bo%future
                else if (quintic) then
                    call quintic_vix_option_strip(vix(i)%side, qp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, qo)
                    price(:,kk) = qo%price
                    futures(:,kk) = qo%future
                else if (sz) then
                    call sz_vix_option_strip(vix(i)%side, zp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, zo)
                    price(:,kk) = zo%price
                    futures(:,kk) = zo%future
                else if (three_halves) then
                    call three_halves_vix_option_strip(vix(i)%side, th(fitted(:,kk)), vix(i)%strike, &
                        vix(i)%maturity, vix(i)%rate, to)
                    price(:,kk) = to%price
                    futures(:,kk) = to%futures
                else
                    call heston_vix_option_strip(vix(i)%side, hp(fitted(:,kk)), vix(i)%strike, vix(i)%maturity, &
                        vix(i)%rate, ho)
                    price(:,kk) = ho%price
                    futures(:,kk) = ho%futures
                end if
            end do
            do j = 1, m
                ! Implied vols on the quoted future for the quote, on each model's own future otherwise.
                iv(1) = vix_option_implied_vol(vix(i)%side(j), vix(i)%futures, vix(i)%strike(j), vix(i)%maturity, &
                    vix(i)%rate, vix(i)%price(j))
                do kk = 1, 2
                    iv(kk+1) = vix_option_implied_vol(vix(i)%side(j), futures(j,kk), vix(i)%strike(j), &
                        vix(i)%maturity, vix(i)%rate, price(j,kk))
                end do
                write(output_unit, '(a,",",es15.7e3,",",i0,7(",",es15.7e3))') 'vix_option', vix(i)%maturity, &
                    vix(i)%side(j), vix(i)%strike(j), vix(i)%price(j), price(j,:), iv%vol
            end do
            deallocate(price, futures, ho, to, fo, so, zo, qo, bo, po, ro, go, lo, dvo, cvo, wo)
        end do
    end subroutine instruments
end program vix_joint_fit
