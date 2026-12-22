! Joint SPX + VIX calibration of one stochastic volatility model, as a
! diagnostic: the same parameters price SPX options, VIX futures and VIX
! options. Residual blocks are weighted separately and reported separately, so
! one can see what fitting VIX costs on SPX and vice versa.
!   Heston: SPX by COS (Fourier fallback), VIX by heston_vix_future and
!           heston_vix_option_strip. A one-factor Heston model cannot produce an
!           upward VIX smile, so on market data the VIX-option block will not fit.
!   3/2:    SPX by three_halves_price_strip, VIX by three_halves_vix_future and
!           three_halves_vix_option_strip. Vol-of-vol rises with variance, and
!           the VIX smile slopes up.
!   4/2:    SPX by four_two_price_strip, VIX by four_two_vix_future and
!           four_two_vix_option_strip (Grasselli 2017): vol a sqrt(v) + b/sqrt(v),
!           Heston at b = 0 and 3/2 at a = 0, seven parameters.
!   SVVJ:   Heston with exponential jumps in the variance (qf_svvj): SPX by
!           svvj_price_strip, VIX by svvj_vix_future and svvj_vix_option_strip,
!           seven parameters. Variance jumps lift the VIX call wing without a
!           large sigma. SVCJ adds correlated price jumps (mu_j, rho_j,
!           delta_j), ten parameters.
!   Schobel-Zhu: Ornstein-Uhlenbeck volatility (qf_schobel_zhu), five
!           parameters (sigma0, kappa, theta, nu, rho): SPX by sz_price_strip,
!           VIX by Gaussian quadrature (sz_vix_future, sz_vix_option_strip).
!   Quintic OU: sigma = g0(t) p(X), p a quintic of a fast OU process
!           (qf_quintic_ou), nine parameters (rho, H, eps, a0, a3, a5, xi0,
!           xi_inf, xi_kappa; a1 = 1): SPX by conditional Monte Carlo with
!           fixed random numbers, VIX by Gaussian quadrature.
!   Two-factor Bergomi: forward variances driven by two OU factors
!           (qf_bergomi2f), ten parameters (nu, theta, k1, k2, rho12, rho_s1,
!           rho_s2, xi0, xi_inf, xi_kappa): SPX by conditional Monte Carlo,
!           VIX by two-dimensional Gaussian quadrature.
!   PDV:    Guyon-Lekeufack four-factor path-dependent volatility (qf_pdv),
!           nine parameters (beta0, beta1, beta2, lambda10, lambda11, theta1,
!           lambda20, lambda21, theta2) and the state at time 0: fitted as a
!           flat state (r1, r2: R1,0 = R1,1 = r1, R2,0 = R2,1 = r2), or held
!           at a given state (from history). SPX and VIX both by Monte Carlo
!           with fixed random numbers, VIX by regression on the state.
!   Quadratic rough Heston: V = a (Z - b)^2 + c, Z a multi-factor lift of a
!           rough Volterra process driven by the volatility noise
!           (qf_qrheston), seven parameters (rho, alpha, lambda, theta, a, b,
!           c; z0 held, since shifting z0, b and theta together changes
!           nothing): SPX and VIX both by Monte Carlo with fixed random
!           numbers, VIX^2 an exact quadratic form in the factors.
!   Rough Bergomi: V = xi0(t) exp(eta X - eta^2 Var X/2), X a multi-factor
!           lift of the Riemann-Liouville process (qf_rbergomi), six
!           parameters (rho, H, eta, xi0, xi_inf, xi_kappa): SPX by
!           conditional Monte Carlo, VIX from exact samples of the factors and
!           a closed form for VIX^2 given them.
!   Lifted rough Heston: the rough Heston model as a multi-factor affine
!           lift (qf_lifted_heston), six parameters (rho, H, nu, lambda,
!           theta, v0): SPX, VIX futures and VIX options all by Fourier
!           methods, so the fit is deterministic.
!   DMR:    Gatheral's double-mean-reverting model (qf_dmr), twelve
!           parameters (v0, vp0, kappa1, kappa2, theta, eta1, eta2, alpha,
!           beta, rho1, rho2, rho12); a parameter whose lower and upper bounds
!           are equal is held there. SPX by conditional Monte Carlo, VIX
!           futures and options by Monte Carlo of (v_T, v'_T), VIX^2 being
!           linear in them.
!   Cont-Kokholm: forward variances driven by a Levy process, the index a
!           Levy process run at their clock (qf_cont_kokholm), eleven
!           parameters (xi0, xi_inf, xi_kappa, sigma_z, k, lambda_j, eta_j,
!           rho, lambda_s, mu_s, delta_s), held as for DMR. VIX futures and
!           options in closed form (COS); SPX by Monte Carlo over the
!           variance driver with Merton prices per path.
! All use the same bounded Levenberg-Marquardt.
module qf_vix_joint
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp, qf_ok, qf_invalid, qf_no_convergence, qf_ill_conditioned, qf_call, qf_put
    use qf_heston, only: heston_parameters, heston_result, heston_cos_price_strip, heston_price_strip
    use qf_heston_calibration, only: heston_price_slice
    use qf_fit_linalg, only: solve, jacobian_rank
    use qf_vix_futures, only: heston_vix_future_result, heston_vix_future, heston_vix_option_result, &
        heston_vix_option_strip
    use qf_three_halves, only: three_halves_parameters, three_halves_result, three_halves_price_strip, &
        three_halves_vix_future_result, three_halves_vix_future, three_halves_vix_option_result, &
        three_halves_vix_option_strip, three_halves_valid
    use qf_four_two, only: four_two_parameters, four_two_result, four_two_price_strip, four_two_vix_future_result, &
        four_two_vix_future, four_two_vix_option_result, four_two_vix_option_strip, four_two_valid
    use qf_svvj, only: svvj_parameters, svvj_result, svvj_price_strip, svvj_vix_future_result, svvj_vix_future, &
        svvj_vix_option_result, svvj_vix_option_strip, svvj_valid
    use qf_schobel_zhu, only: sz_parameters, sz_result, sz_price_strip, sz_vix_result, sz_vix_future, &
        sz_vix_option_strip, sz_valid
    use qf_quintic_ou, only: quintic_parameters, quintic_result, quintic_price_strip, quintic_vix_result, &
        quintic_vix_future, quintic_vix_option_strip, quintic_valid, quintic_default_paths, quintic_default_steps
    use qf_bergomi2f, only: bergomi2f_parameters, bergomi2f_result, bergomi2f_price_strip, bergomi2f_vix_result, &
        bergomi2f_vix_future, bergomi2f_vix_option_strip, bergomi2f_valid
    use qf_pdv, only: pdv_parameters, pdv_result, pdv_price_strip, pdv_vix_result, pdv_vix_future, &
        pdv_vix_option_strip, pdv_valid, pdv_default_paths, pdv_default_steps
    use qf_qrheston, only: qrh_parameters, qrh_result, qrh_price_strip, qrh_vix_result, qrh_vix_future, &
        qrh_vix_option_strip, qrh_valid, qrh_default_paths, qrh_default_steps
    use qf_lifted_heston, only: lrh_parameters, lrh_result, lrh_vix_result, lrh_valid, lrh_price_strip, &
        lrh_vix_future, lrh_vix_option_strip
    use qf_rbergomi, only: rbergomi_parameters, rbergomi_result, rbergomi_price_strip, rbergomi_vix_result, &
        rbergomi_vix_future, rbergomi_vix_option_strip, rbergomi_valid, rbergomi_default_paths, rbergomi_default_steps
    use qf_cont_kokholm, only: ck_parameters, ck_result, ck_price_strip, ck_vix_result, ck_vix_future, &
        ck_vix_option_strip, ck_valid, ck_default_paths
    use qf_dmr, only: dmr_parameters, dmr_result, dmr_price_strip, dmr_vix_result, dmr_vix_future, &
        dmr_vix_option_strip, dmr_valid, dmr_default_paths, dmr_default_steps
    use qf_garch_options, only: garch_q_parameters, garch_q_result, garch_q_vix_result, garch_q_price_strip, &
        garch_q_vix_future, garch_q_vix_option_strip, garch_q_valid, garch_q_vector, garch_q_model, &
        garch_default_paths, garch_nagarch, garch_hn, garch_rg, garch_q_np
    implicit none
    private
    integer, parameter :: heston_kind = 1, three_halves_kind = 2, four_two_kind = 3, svvj_kind = 4, sz_kind = 5, quintic_kind = 6, bergomi_kind = 7, &
        pdv_kind = 8, qrh_kind = 9, rbergomi_kind = 10, lrh_kind = 11, dmr_kind = 12, ck_kind = 13, &
        garch_nag_kind = 14, garch_hn_kind = 15, garch_rg_kind = 16

    ! One VIX option expiry. futures is the quoted futures price, used only to
    ! scale this slice's residuals; premiums are present values in index points.
    type, public :: vix_option_slice
        real(dp) :: maturity, rate, futures
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)
    end type vix_option_slice

    type, public :: vix_joint_fit_result
        type(heston_parameters) :: model
        real(dp) :: rmse                 ! weighted, all rows
        real(dp) :: spx_rmse             ! (model - market) / spot
        real(dp) :: futures_rmse         ! (model - quote) / quote
        real(dp) :: options_rmse         ! (model - market) / futures
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type vix_joint_fit_result

    type, public :: three_halves_joint_fit_result
        type(three_halves_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type three_halves_joint_fit_result

    type, public :: four_two_joint_fit_result
        type(four_two_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
        integer :: start_index = 0       ! 1 for start, 1 + k for more_starts(k)
    end type four_two_joint_fit_result

    type, public :: svvj_joint_fit_result
        type(svvj_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type svvj_joint_fit_result

    ! Heston -> SVVJ -> SVCJ, each stage started from the one before.
    ! svcj is the best of the SVCJ starts, svcj_start says which (1 for the
    ! price jumps of start, 1 + k for price_jump_starts(:,k)).
    type, public :: svcj_staged_result
        type(vix_joint_fit_result) :: heston
        type(svvj_joint_fit_result) :: svvj, svcj
        integer :: svcj_start = 0
        integer :: evaluations = 0       ! all stages
    end type svcj_staged_result

    public :: fit_heston_spx_vix, heston_spx_vix_residuals
    public :: fit_three_halves_spx_vix, three_halves_spx_vix_residuals
    public :: fit_four_two_spx_vix, four_two_spx_vix_residuals
    public :: fit_svvj_spx_vix, fit_svcj_spx_vix, svvj_spx_vix_residuals, fit_svcj_staged
    public :: fit_sz_spx_vix, sz_spx_vix_residuals
    public :: fit_quintic_spx_vix, quintic_spx_vix_residuals
    public :: fit_bergomi2f_spx_vix, bergomi2f_spx_vix_residuals
    public :: fit_pdv_spx_vix, pdv_spx_vix_residuals
    public :: fit_qrh_spx_vix, qrh_spx_vix_residuals
    public :: fit_rbergomi_spx_vix, rbergomi_spx_vix_residuals
    public :: fit_lrh_spx_vix, lrh_spx_vix_residuals
    public :: fit_dmr_spx_vix, dmr_spx_vix_residuals
    public :: fit_ck_spx_vix, ck_spx_vix_residuals
    public :: fit_garch_spx_vix

    type, public :: ck_joint_fit_result
        type(ck_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
        real(dp) :: reference_intensity      ! of the variance jumps in the SPX Monte Carlo
    end type ck_joint_fit_result

    type, public :: garch_joint_fit_result
        type(garch_q_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type garch_joint_fit_result

    type, public :: dmr_joint_fit_result
        type(dmr_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type dmr_joint_fit_result

    type, public :: lrh_joint_fit_result
        type(lrh_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type lrh_joint_fit_result

    type, public :: rbergomi_joint_fit_result
        type(rbergomi_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type rbergomi_joint_fit_result

    type, public :: qrh_joint_fit_result
        type(qrh_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type qrh_joint_fit_result

    type, public :: pdv_joint_fit_result
        type(pdv_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type pdv_joint_fit_result

    type, public :: bergomi2f_joint_fit_result
        type(bergomi2f_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type bergomi2f_joint_fit_result

    type, public :: quintic_joint_fit_result
        type(quintic_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type quintic_joint_fit_result

    type, public :: sz_joint_fit_result
        type(sz_parameters) :: model
        real(dp) :: rmse, spx_rmse, futures_rmse, options_rmse
        integer :: status, iterations, rank, evaluations
        logical :: at_bound
    end type sz_joint_fit_result
contains
    ! weights = [spx, futures, options] multiply each block's residuals; a zero
    ! weight leaves that market out of the fit but it is still reported.
    function fit_heston_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(heston_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(vix_joint_fit_result) :: out
        real(dp) :: lo(5), hi(5), x(5), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = vix_joint_fit_result(heston_parameters(nan, nan, nan, nan, nan), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        lo = heston_vector(lower)
        hi = heston_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (any(lo(1:4) < 0) .or. any(hi(1:4) > 100) .or. lo(5) <= -1 .or. hi(5) >= 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(heston_kind, spx, futures_maturity, futures_price, vix, heston_vector(start), lo, hi, &
            weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound)
        if (out%status == qf_invalid) return
        out%model = heston_parameters(x(1), x(2), x(3), x(4), x(5))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_heston_spx_vix

    ! The same fit for the 3/2 model. Bounds: v0 and epsilon positive, kappa
    ! and theta non-negative, |rho| < 1; parameter sets that break the
    ! martingale condition are rejected as trial steps.
    function fit_three_halves_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, &
            weights, max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(three_halves_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(three_halves_joint_fit_result) :: out
        real(dp) :: lo(5), hi(5), x(5), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = three_halves_joint_fit_result(three_halves_parameters(nan, nan, nan, nan, nan), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        lo = three_halves_vector(lower)
        hi = three_halves_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(1) <= 0 .or. lo(2) < 0 .or. lo(3) < 0 .or. lo(4) <= 0 .or. lo(5) <= -1 .or. hi(5) >= 1) return
        if (hi(1) > 10 .or. hi(2) > 1000 .or. hi(3) > 10 .or. hi(4) > 100) return
        if (.not. three_halves_valid(start)) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(three_halves_kind, spx, futures_maturity, futures_price, vix, three_halves_vector(start), &
            lo, hi, weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound)
        if (out%status == qf_invalid) return
        out%model = three_halves_parameters(x(1), x(2), x(3), x(4), x(5))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_three_halves_spx_vix

    ! Schobel-Zhu, five parameters (sigma0, kappa, theta, nu, rho). kappa and
    ! nu must have positive lower bounds; sigma0 and theta move on a log scale
    ! when their lower bounds are positive, kappa and nu always do.
    function fit_sz_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(sz_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(sz_joint_fit_result) :: out
        real(dp) :: lo(5), hi(5), x(5), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = sz_joint_fit_result(sz_parameters(nan, nan, nan, nan, nan), nan, nan, nan, nan, qf_invalid, 0, 0, 0, &
            .false.)
        lo = sz_vector(lower)
        hi = sz_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(2) <= 0 .or. lo(4) <= 0 .or. lo(5) < -1 .or. hi(5) > 1 .or. any(hi < lo)) return
        if (.not. (sz_valid(lower) .and. sz_valid(upper) .and. sz_valid(start))) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(sz_kind, spx, futures_maturity, futures_price, vix, sz_vector(start), lo, hi, weights, limit, &
            x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, out%at_bound)
        if (out%status == qf_invalid) return
        out%model = sz_parameters(x(1), x(2), x(3), x(4), x(5))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_sz_spx_vix

    ! Quintic OU, nine parameters (rho, H, eps, a0, a3, a5, xi0, xi_inf,
    ! xi_kappa); a1 is fixed at 1 (an overall scale of p cancels). The start's
    ! a1 is ignored. eps, the a's and the xi's move on a log scale when their
    ! lower bounds are positive. paths and steps_per_year set the SPX Monte
    ! Carlo (defaults quintic_default_paths, quintic_default_steps); its random
    ! numbers are fixed, so the residuals are smooth in the parameters.
    function fit_quintic_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths, steps_per_year) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(quintic_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths, steps_per_year
        type(quintic_joint_fit_result) :: out
        real(dp) :: lo(9), hi(9), x(9), nan, blocks(3)
        integer :: limit, mc(2)

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = quintic_joint_fit_result(quintic_parameters(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan), nan, &
            nan, nan, nan, qf_invalid, 0, 0, 0, .false.)
        lo = quintic_vector(lower)
        hi = quintic_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(1) < -1 .or. hi(1) > 1 .or. lo(2) <= -0.5_dp .or. hi(2) >= 0.5_dp .or. lo(3) <= 0 .or. &
            lo(8) <= 0 .or. any(lo(7:9) < 0) .or. any(hi < lo)) return
        if (.not. quintic_valid(quintic_model(quintic_vector(start)))) return
        mc = [quintic_default_paths, quintic_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        if (mc(1) < 2 .or. mc(2) < 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(quintic_kind, spx, futures_maturity, futures_price, vix, quintic_vector(start), lo, hi, &
            weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound, mc)
        if (out%status == qf_invalid) return
        out%model = quintic_model(x)
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_quintic_spx_vix

    ! Two-factor Bergomi, ten parameters (nu, theta, k1, k2, rho12, rho_s1,
    ! rho_s2, xi0, xi_inf, xi_kappa). nu, k1, k2 and the xi's move on a log
    ! scale when their lower bounds are positive. Trial points with an
    ! indefinite correlation matrix are invalid. paths and steps_per_year set
    ! the SPX Monte Carlo, as for the quintic fit.
    function fit_bergomi2f_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths, steps_per_year) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(bergomi2f_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths, steps_per_year
        type(bergomi2f_joint_fit_result) :: out
        real(dp) :: lo(10), hi(10), x(10), nan, blocks(3)
        integer :: limit, mc(2)

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = bergomi2f_joint_fit_result(bergomi2f_parameters(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan), &
            nan, nan, nan, nan, qf_invalid, 0, 0, 0, .false.)
        lo = bergomi2f_vector(lower)
        hi = bergomi2f_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(1) < 0 .or. lo(2) < 0 .or. hi(2) > 1 .or. lo(3) <= 0 .or. lo(4) <= 0 .or. any(lo(5:7) < -1) .or. &
            any(hi(5:7) > 1) .or. lo(8) <= 0 .or. lo(9) <= 0 .or. lo(10) < 0 .or. any(hi < lo)) return
        if (.not. bergomi2f_valid(start)) return
        mc = [quintic_default_paths, quintic_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        if (mc(1) < 2 .or. mc(2) < 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(bergomi_kind, spx, futures_maturity, futures_price, vix, bergomi2f_vector(start), lo, hi, &
            weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound, mc)
        if (out%status == qf_invalid) return
        out%model = bergomi2f_model(x)
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_bergomi2f_spx_vix

    ! Cont-Kokholm, eleven parameters (xi0, xi_inf, xi_kappa, sigma_z, k,
    ! lambda_j, eta_j, rho, lambda_s, mu_s, delta_s). A parameter with lower =
    ! upper is held there; positive parameters move on a log scale. paths
    ! sets the SPX Monte Carlo (default ck_default_paths). Its variance jumps
    ! are drawn at a fixed reference intensity, start's lambda_j (or the
    ! geometric mean of its bounds when that is 0), and reweighted, so the
    ! residuals are smooth in every parameter.
    function fit_ck_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(ck_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths
        type(ck_joint_fit_result) :: out
        real(dp) :: lo(11), hi(11), st(11), nan, blocks(3), fixed(23)
        real(dp), allocatable :: x(:)
        logical :: free(11)
        integer :: limit, mc(2), nf

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = ck_joint_fit_result(ck_parameters(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, nan), &
            nan, nan, nan, nan, qf_invalid, 0, 0, 0, .false., nan)
        lo = ck_vector(lower)
        hi = ck_vector(upper)
        st = ck_vector(start)
        if (.not. all(ieee_is_finite([lo, hi, st]))) return
        if (any(hi < lo) .or. lo(1) <= 0 .or. lo(2) <= 0 .or. lo(3) < 0 .or. lo(4) < 0 .or. lo(5) <= 0 .or. &
            lo(6) < 0 .or. lo(7) < 0 .or. hi(7) >= 0.99_dp .or. lo(8) < -1 .or. hi(8) > 1 .or. lo(9) < 0 .or. &
            lo(11) < 0) return
        free = lo < hi
        nf = count(free)
        if (nf == 0) return
        where (.not. free) st = lo
        if (.not. ck_valid(ck_model(st))) return
        out%reference_intensity = st(6)
        if (.not. (out%reference_intensity > 0)) out%reference_intensity = sqrt(max(lo(6), 0.01_dp)*max(hi(6), &
            0.01_dp))
        fixed(1:11) = merge(0.0_dp, 1.0_dp, free)
        fixed(12:22) = st
        fixed(23) = out%reference_intensity
        mc = [ck_default_paths, 1]
        if (present(paths)) mc(1) = paths
        if (mc(1) < 2) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        allocate(x(nf))
        call fit_core(ck_kind, spx, futures_maturity, futures_price, vix, pack(st, free), pack(lo, free), &
            pack(hi, free), weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, &
            out%evaluations, out%at_bound, mc, fixed)
        if (out%status == qf_invalid) return
        out%model = ck_model(unpack(x, free, st))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_ck_spx_vix

    ! Gatheral's DMR model, twelve parameters (v0, vp0, kappa1, kappa2, theta,
    ! eta1, eta2, alpha, beta, rho1, rho2, rho12). A parameter with lower =
    ! upper is held at that value and the others are fitted; positive
    ! parameters move on a log scale. paths and steps_per_year set both Monte
    ! Carlos (defaults dmr_default_paths, dmr_default_steps); their random
    ! numbers are fixed, so the residuals are smooth in the parameters.
    function fit_dmr_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths, steps_per_year) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(dmr_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths, steps_per_year
        type(dmr_joint_fit_result) :: out
        real(dp) :: lo(12), hi(12), st(12), nan, blocks(3), fixed(24)
        real(dp), allocatable :: x(:)
        logical :: free(12)
        integer :: limit, mc(2), nf

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = dmr_joint_fit_result(dmr_parameters(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, nan), &
            nan, nan, nan, nan, qf_invalid, 0, 0, 0, .false.)
        lo = dmr_vector(lower)
        hi = dmr_vector(upper)
        st = dmr_vector(start)
        if (.not. all(ieee_is_finite([lo, hi, st]))) return
        if (any(hi < lo) .or. any(lo([1, 2, 3, 4, 5]) <= 0) .or. any(lo(6:7) < 0) .or. any(lo(8:9) < 0.5_dp) .or. &
            any(hi(8:9) > 1.5_dp) .or. any(lo(10:12) < -1) .or. any(hi(10:12) > 1)) return
        free = lo < hi
        nf = count(free)
        if (nf == 0) return
        where (.not. free) st = lo
        if (.not. dmr_valid(dmr_model(st))) return
        fixed(1:12) = merge(0.0_dp, 1.0_dp, free)
        fixed(13:24) = st
        mc = [dmr_default_paths, dmr_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        if (mc(1) < 2 .or. mc(2) < 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        allocate(x(nf))
        call fit_core(dmr_kind, spx, futures_maturity, futures_price, vix, pack(st, free), pack(lo, free), &
            pack(hi, free), weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, &
            out%evaluations, out%at_bound, mc, fixed)
        if (out%status == qf_invalid) return
        out%model = dmr_model(unpack(x, free, st))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_dmr_spx_vix

    ! GARCH under the pricing measure (qf_garch_options): NAGARCH,
    ! Heston-Nandi or Realized GARCH by start%kind, eight parameters (h1,
    ! omega, alpha, beta, asym, nig_alpha, nig_beta, eta; eta is held at 0
    ! except for Realized GARCH); a parameter with lower = upper is held
    ! (nig_alpha held at 0: normal shocks). Parameters with positive lower
    ! bounds move on a log scale. paths sets the Monte Carlo (default garch_default_paths); its
    ! random numbers are fixed, so the residuals are smooth in the parameters.
    function fit_garch_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(garch_q_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths
        type(garch_joint_fit_result) :: out
        real(dp) :: lo(garch_q_np), hi(garch_q_np), st(garch_q_np), nan, blocks(3), fixed(2*garch_q_np)
        real(dp), allocatable :: x(:)
        logical :: free(garch_q_np)
        integer :: limit, mc(2), nf, kind

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = garch_joint_fit_result(garch_q_model(start%kind, [(nan, nf = 1, garch_q_np)]), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        if (start%kind == garch_nagarch) then
            kind = garch_nag_kind
        else if (start%kind == garch_hn) then
            kind = garch_hn_kind
        else if (start%kind == garch_rg) then
            kind = garch_rg_kind
        else
            return
        end if
        lo = garch_q_vector(lower)
        hi = garch_q_vector(upper)
        st = garch_q_vector(start)
        if (.not. all(ieee_is_finite([lo, hi, st]))) return
        if (any(hi < lo)) return
        if (kind == garch_rg_kind) then
            if (lo(1) <= 0 .or. lo(4) <= -1 .or. hi(4) >= 1 .or. lo(8) < 0) return
        else
            if (any(lo(1:3) <= 0) .or. lo(4) < 0 .or. hi(8) /= 0) return
        end if
        free = lo < hi
        nf = count(free)
        if (nf == 0) return
        if (.not. garch_q_valid(garch_q_model(start%kind, st))) return
        fixed(1:garch_q_np) = merge(0.0_dp, 1.0_dp, free)
        fixed(garch_q_np + 1:) = st
        mc = [garch_default_paths, 252]
        if (present(paths)) mc(1) = paths
        if (mc(1) < 2) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        allocate(x(nf))
        call fit_core(kind, spx, futures_maturity, futures_price, vix, pack(st, free), pack(lo, free), &
            pack(hi, free), weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, &
            out%evaluations, out%at_bound, mc, fixed)
        if (out%status == qf_invalid) return
        out%model = garch_q_model(start%kind, unpack(x, free, st))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_garch_spx_vix

    ! Quadratic rough Heston, seven parameters (rho, alpha, lambda, theta, a,
    ! b, c), with start's z0 and number of factors held: shifting z0, b and
    ! theta by the same amount shifts Z and leaves the model unchanged, so z0
    ! only sets the origin. lambda, a and c move on a log
    ! scale when their lower bounds are positive. paths and steps_per_year
    ! set both Monte Carlos (defaults qrh_default_paths, qrh_default_steps);
    ! their random numbers are fixed, so the residuals are smooth in the
    ! parameters.
    function fit_qrh_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths, steps_per_year) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(qrh_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths, steps_per_year
        type(qrh_joint_fit_result) :: out
        real(dp) :: lo(9), hi(9), x(9), x0(9), nan, blocks(3)
        integer :: limit, mc(2)

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = qrh_joint_fit_result(qrh_parameters(nan, nan, nan, nan, nan, nan, nan, nan, start%factors), nan, &
            nan, nan, nan, qf_invalid, 0, 0, 0, .false.)
        lo = qrh_vector(lower)
        hi = qrh_vector(upper)
        x0 = qrh_vector(start)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(1) < -1 .or. hi(1) > 1 .or. lo(2) <= 0.5_dp .or. hi(2) >= 1 .or. lo(3) < 0 .or. lo(5) <= 0 .or. &
            lo(7) <= 0 .or. any(hi(1:7) < lo(1:7))) return
        if (.not. qrh_valid(start)) return
        mc = [qrh_default_paths, qrh_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        if (mc(1) < 2 .or. mc(2) < 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(qrh_kind, spx, futures_maturity, futures_price, vix, x0(1:7), lo(1:7), hi(1:7), &
            weights, limit, x(1:7), out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound, mc, fixed=x0(8:9))
        if (out%status == qf_invalid) return
        x(8:9) = x0(8:9)
        out%model = qrh_model(x)
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_qrh_spx_vix

    ! Rough Bergomi, six parameters (rho, H, eta, xi0, xi_inf, xi_kappa), with
    ! start's number of factors. eta and the xi's move on a log scale when
    ! their lower bounds are positive. paths and steps_per_year set the Monte
    ! Carlos (defaults rbergomi_default_paths, rbergomi_default_steps; the VIX
    ! needs no steps); their random numbers are fixed.
    function fit_rbergomi_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths, steps_per_year) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(rbergomi_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths, steps_per_year
        type(rbergomi_joint_fit_result) :: out
        real(dp) :: lo(7), hi(7), x(7), x0(7), nan, blocks(3)
        integer :: limit, mc(2)

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = rbergomi_joint_fit_result(rbergomi_parameters(nan, nan, nan, nan, nan, nan, start%factors), nan, &
            nan, nan, nan, qf_invalid, 0, 0, 0, .false.)
        lo = rbergomi_vector(lower)
        hi = rbergomi_vector(upper)
        x0 = rbergomi_vector(start)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(1) < -1 .or. hi(1) > 1 .or. lo(2) <= 0 .or. hi(2) >= 0.5_dp .or. lo(3) < 0 .or. any(lo(4:6) < 0) .or. &
            lo(5) <= 0 .or. any(hi(1:6) < lo(1:6))) return
        if (.not. rbergomi_valid(start)) return
        mc = [rbergomi_default_paths, rbergomi_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        if (mc(1) < 8 .or. mc(2) < 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(rbergomi_kind, spx, futures_maturity, futures_price, vix, x0(1:6), lo(1:6), hi(1:6), &
            weights, limit, x(1:6), out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound, mc, fixed=x0(7:7))
        if (out%status == qf_invalid) return
        x(7) = x0(7)
        out%model = rbergomi_model(x)
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_rbergomi_spx_vix

    ! Lifted rough Heston, six parameters (rho, H, nu, lambda, theta, v0), with
    ! start's number of factors (one, the Heston model, if H = 1/2). nu,
    ! lambda, theta and v0 move on a log scale when their lower bounds are
    ! positive. No Monte Carlo.
    function fit_lrh_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(lrh_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(lrh_joint_fit_result) :: out
        real(dp) :: lo(7), hi(7), x(7), x0(7), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = lrh_joint_fit_result(lrh_parameters(nan, nan, nan, nan, nan, nan, start%factors), nan, nan, nan, &
            nan, qf_invalid, 0, 0, 0, .false.)
        lo = lrh_vector(lower)
        hi = lrh_vector(upper)
        x0 = lrh_vector(start)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (lo(1) < -1 .or. hi(1) > 1 .or. lo(2) <= 0 .or. hi(2) > 0.5_dp .or. lo(3) <= 0 .or. lo(4) < 0 .or. &
            lo(5) < 0 .or. lo(6) <= 0 .or. any(hi(1:6) < lo(1:6))) return
        if (.not. lrh_valid(start)) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(lrh_kind, spx, futures_maturity, futures_price, vix, x0(1:6), lo(1:6), hi(1:6), &
            weights, limit, x(1:6), out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound, fixed=x0(7:7))
        if (out%status == qf_invalid) return
        x(7) = x0(7)
        out%model = lrh_model(x)
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_lrh_spx_vix

    ! Guyon-Lekeufack PDV. start, lower and upper give beta0, beta1, beta2, the
    ! kernels, and the time-0 state: without state, the fit has eleven
    ! parameters, the nine and a flat state (r1, r2) taken from r10 and r20 of
    ! start/lower/upper (r11, r21 ignored); with state = (R1,0, R1,1, R2,0,
    ! R2,1), say from pdv_with_history, the state is held and nine are fitted.
    ! sigma_min and sigma_max come from start. beta0, the lambdas and r2 move on
    ! a log scale when their lower bounds are positive. paths and
    ! steps_per_year set both Monte Carlos (defaults pdv_default_paths and
    ! pdv_default_steps).
    function fit_pdv_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, paths, steps_per_year, state) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(pdv_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations, paths, steps_per_year
        real(dp), intent(in), optional :: state(4)
        type(pdv_joint_fit_result) :: out
        real(dp) :: lo(11), hi(11), x0(11), x(11), nan, blocks(3), bounds(2)
        integer :: limit, mc(2), np

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = pdv_joint_fit_result(pdv_parameters(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, nan, nan), &
            nan, nan, nan, nan, qf_invalid, 0, 0, 0, .false.)
        np = 11
        if (present(state)) np = 9
        bounds = [start%sigma_min, start%sigma_max]
        lo = pdv_vector(lower)
        hi = pdv_vector(upper)
        x0 = pdv_vector(start)
        if (.not. all(ieee_is_finite([lo(:np), hi(:np)]))) return
        if (lo(3) < 0 .or. lo(6) < 0 .or. hi(6) > 1 .or. lo(9) < 0 .or. hi(9) > 1 .or. any(lo(4:5) <= 0) .or. &
            any(lo(7:8) <= 0) .or. any(hi(:np) < lo(:np))) return
        if (np == 11) then
            if (lo(11) < 0) return
            if (.not. pdv_valid(pdv_model([x0, bounds]))) return
        else
            if (.not. pdv_valid(pdv_model([x0(:9), state, bounds]))) return
        end if
        mc = [pdv_default_paths, pdv_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        if (mc(1) < 4 .or. mc(2) < 1) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        if (np == 11) then
            call fit_core(pdv_kind, spx, futures_maturity, futures_price, vix, x0, lo, hi, weights, limit, x, &
                out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, out%at_bound, mc, bounds)
            if (out%status == qf_invalid) return
            out%model = pdv_model([x, bounds])
        else
            call fit_core(pdv_kind, spx, futures_maturity, futures_price, vix, x0(:9), lo(:9), hi(:9), weights, &
                limit, x(:9), out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
                out%at_bound, mc, [state, bounds])
            if (out%status == qf_invalid) return
            out%model = pdv_model([x(:9), state, bounds])
        end if
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_pdv_spx_vix

    ! The same fit for the 4/2 model, seven parameters (v0, kappa, theta,
    ! sigma, rho, a, b). Bounds: v0, kappa, theta, sigma positive, a, b
    ! non-negative, |rho| < 1. sigma is capped by the Feller and martingale
    ! conditions (a face of the unit box, see fit_core). The start must be
    ! valid. more_starts adds starting points (invalid ones are skipped); the
    ! fit with the lowest weighted RMSE is returned, and start_index says which.
    ! One rho gives the Heston and 3/2 terms opposite leverage, so a Heston-like
    ! start (rho < 0) and a 3/2-like one (four_two_from_three_halves, rho > 0)
    ! can end in different basins.
    function fit_four_two_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, &
            weights, max_iterations, more_starts) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(four_two_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(four_two_parameters), intent(in), optional :: more_starts(:)
        type(four_two_joint_fit_result) :: out, trial
        real(dp) :: lo(7), hi(7), x(7), nan, blocks(3)
        integer :: limit, k

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = four_two_joint_fit_result(four_two_parameters(nan, nan, nan, nan, nan, nan, nan), nan, nan, nan, &
            nan, qf_invalid, 0, 0, 0, .false., 0)
        lo = four_two_vector(lower)
        hi = four_two_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (any(lo(1:4) <= 0) .or. lo(5) <= -1 .or. hi(5) >= 1 .or. lo(6) < 0 .or. lo(7) < 0) return
        if (hi(1) > 10 .or. hi(2) > 1000 .or. hi(3) > 10 .or. hi(4) > 100 .or. hi(6) > 100 .or. hi(7) > 100) return
        if (.not. four_two_valid(start)) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        out = one_start(start, 1)
        if (out%status == qf_invalid) return
        if (.not. present(more_starts)) return
        do k = 1, size(more_starts)
            if (.not. four_two_valid(more_starts(k))) cycle
            trial = one_start(more_starts(k), k + 1)
            if (trial%status == qf_invalid) cycle
            trial%evaluations = trial%evaluations + out%evaluations
            if (trial%rmse < out%rmse .or. .not. ieee_is_finite(out%rmse)) then
                out = trial
            else
                out%evaluations = trial%evaluations
            end if
        end do
    contains
        function one_start(p, index) result(res)
            type(four_two_parameters), intent(in) :: p
            integer, intent(in) :: index
            type(four_two_joint_fit_result) :: res

            res = four_two_joint_fit_result(four_two_parameters(nan, nan, nan, nan, nan, nan, nan), nan, nan, nan, &
                nan, qf_invalid, 0, 0, 0, .false., index)
            if (any(four_two_vector(p) < lo) .or. any(four_two_vector(p) > hi)) return
            call fit_core(four_two_kind, spx, futures_maturity, futures_price, vix, four_two_vector(p), &
                lo, hi, weights, limit, x, res%rmse, blocks, res%status, res%iterations, res%rank, res%evaluations, &
                res%at_bound)
            if (res%status == qf_invalid) return
            res%model = four_two_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7))
            res%spx_rmse = blocks(1)
            res%futures_rmse = blocks(2)
            res%options_rmse = blocks(3)
        end function one_start
    end function fit_four_two_spx_vix

    ! The same fit for SVCJ, ten parameters: the seven of SVVJ, then mu_j,
    ! rho_j and delta_j. Bounds as for SVVJ, plus |mu_j| <= 1, |rho_j| <= 10,
    ! 0 <= delta_j <= 1; trial points with eta rho_j >= 1 are rejected.
    function fit_svcj_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(svvj_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(svvj_joint_fit_result) :: out
        real(dp) :: lo(10), hi(10), x(10), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = svvj_joint_fit_result(svvj_parameters(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan), nan, nan, &
            nan, nan, qf_invalid, 0, 0, 0, .false.)
        lo = svcj_vector(lower)
        hi = svcj_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (any(lo(1:4) <= 0) .or. lo(5) <= -1 .or. hi(5) >= 1 .or. lo(6) < 0 .or. lo(7) < 0) return
        if (hi(1) > 100 .or. hi(2) > 1.0e4_dp .or. hi(3) > 100 .or. hi(4) > 100 .or. hi(6) > 1.0e3_dp .or. &
            hi(7) > 100) return
        if (lo(8) < -1 .or. hi(8) > 1 .or. lo(9) < -10 .or. hi(9) > 10 .or. lo(10) < 0 .or. hi(10) > 1) return
        if (.not. svvj_valid(start)) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(svvj_kind, spx, futures_maturity, futures_price, vix, svcj_vector(start), lo, hi, &
            weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound)
        if (out%status == qf_invalid) return
        out%model = svvj_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_svcj_spx_vix

    ! Staged SVCJ fit. Ten parameters fitted at once depend on the start: on the
    ! skewed fixture a generic start stalls at twice the VIX-option error of
    ! SVVJ, a model SVCJ contains. So fit Heston from start's diffusion part,
    ! then SVVJ from that fit with start's lambda and eta, then SVCJ from the
    ! SVVJ fit with start's price jumps and with each column (mu_j, rho_j,
    ! delta_j) of price_jump_starts, keeping the best. Starts are clipped into
    ! the bounds; price-jump starts that break eta rho_j < 1 are skipped. A
    ! stage that fails (status invalid) ends the chain, and later stages stay
    ! invalid.
    function fit_svcj_staged(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations, price_jump_starts) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(svvj_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        real(dp), intent(in), optional :: price_jump_starts(:,:)
        type(svcj_staged_result) :: out
        type(svvj_joint_fit_result) :: trial
        type(svvj_parameters) :: p
        real(dp) :: lo(10), hi(10), nan, jumps(3)
        integer :: limit, k, nextra

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out%heston = vix_joint_fit_result(heston_parameters(nan, nan, nan, nan, nan), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        out%svvj = svvj_joint_fit_result(svvj_parameters(nan, nan, nan, nan, nan, nan, nan, nan, nan, nan), nan, &
            nan, nan, nan, qf_invalid, 0, 0, 0, .false.)
        out%svcj = out%svvj
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        nextra = 0
        if (present(price_jump_starts)) then
            if (size(price_jump_starts, 1) /= 3) return
            nextra = size(price_jump_starts, 2)
        end if
        lo = svcj_vector(lower)
        hi = svcj_vector(upper)
        if (.not. svvj_valid(start)) return

        out%heston = fit_heston_spx_vix(spx, futures_maturity, futures_price, vix, &
            heston_parameters(start%v0, start%kappa, start%theta, start%sigma, start%rho), &
            heston_parameters(lo(1), lo(2), lo(3), lo(4), lo(5)), heston_parameters(hi(1), hi(2), hi(3), hi(4), &
            hi(5)), weights, limit)
        out%evaluations = out%heston%evaluations
        if (out%heston%status == qf_invalid) return

        p = start
        p%v0 = out%heston%model%v0
        p%kappa = out%heston%model%kappa
        p%theta = out%heston%model%theta
        p%sigma = out%heston%model%sigma
        p%rho = out%heston%model%rho
        p = clip(p)
        out%svvj = fit_svvj_spx_vix(spx, futures_maturity, futures_price, vix, p, lower, upper, weights, limit)
        out%evaluations = out%evaluations + out%svvj%evaluations
        if (out%svvj%status == qf_invalid) return

        do k = 0, nextra
            if (k == 0) then
                jumps = [start%mu_j, start%rho_j, start%delta_j]
            else
                jumps = price_jump_starts(:,k)
            end if
            p = out%svvj%model
            p%mu_j = jumps(1)
            p%rho_j = jumps(2)
            p%delta_j = jumps(3)
            p = clip(p)
            if (.not. svvj_valid(p)) cycle
            trial = fit_svcj_spx_vix(spx, futures_maturity, futures_price, vix, p, lower, upper, weights, limit)
            out%evaluations = out%evaluations + trial%evaluations
            if (trial%status == qf_invalid) cycle
            if (out%svcj%status == qf_invalid .or. trial%rmse < out%svcj%rmse) then
                out%svcj = trial
                out%svcj_start = k + 1
            end if
        end do
    contains
        pure type(svvj_parameters) function clip(q) result(c)
            type(svvj_parameters), intent(in) :: q
            real(dp) :: x(10)

            x = min(hi, max(lo, svcj_vector(q)))
            c = svvj_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10))
        end function clip
    end function fit_svcj_staged

    ! The same fit for Heston with jumps in the variance, seven parameters
    ! (v0, kappa, theta, sigma, rho, lambda, eta). Bounds: v0, kappa, theta,
    ! sigma positive, lambda and eta non-negative, |rho| < 1. No Feller face:
    ! the model is valid on the whole box. Price jumps are zero (the price-jump
    ! fields of start, lower and upper are ignored); fit_svcj_spx_vix fits them.
    function fit_svvj_spx_vix(spx, futures_maturity, futures_price, vix, start, lower, upper, weights, &
            max_iterations) result(out)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        type(svvj_parameters), intent(in) :: start, lower, upper
        integer, intent(in), optional :: max_iterations
        type(svvj_joint_fit_result) :: out
        real(dp) :: lo(7), hi(7), x(7), nan, blocks(3)
        integer :: limit

        nan = ieee_value(0.0_dp, ieee_quiet_nan)
        out = svvj_joint_fit_result(svvj_parameters(nan, nan, nan, nan, nan, nan, nan), nan, nan, nan, nan, &
            qf_invalid, 0, 0, 0, .false.)
        lo = svvj_vector(lower)
        hi = svvj_vector(upper)
        if (.not. all(ieee_is_finite([lo, hi]))) return
        if (any(lo(1:4) <= 0) .or. lo(5) <= -1 .or. hi(5) >= 1 .or. lo(6) < 0 .or. lo(7) < 0) return
        if (hi(1) > 100 .or. hi(2) > 1.0e4_dp .or. hi(3) > 100 .or. hi(4) > 100 .or. hi(6) > 1.0e3_dp .or. &
            hi(7) > 100) return
        if (.not. svvj_valid(start)) return
        limit = 100
        if (present(max_iterations)) limit = max_iterations
        call fit_core(svvj_kind, spx, futures_maturity, futures_price, vix, svvj_vector(start), lo, hi, &
            weights, limit, x, out%rmse, blocks, out%status, out%iterations, out%rank, out%evaluations, &
            out%at_bound)
        if (out%status == qf_invalid) return
        out%model = svvj_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7))
        out%spx_rmse = blocks(1)
        out%futures_rmse = blocks(2)
        out%options_rmse = blocks(3)
    end function fit_svvj_spx_vix

    ! Bounded Levenberg-Marquardt on the unit box x = (theta - lo)/(hi - lo),
    ! as in qf_heston_calibration: projected steps at the bounds, lambda x8 on a
    ! rejected trial and x0.25 on an accepted one, central-difference Jacobian.
    subroutine fit_core(kind, spx, futures_maturity, futures_price, vix, start, lo, hi, weights, limit, &
            xfit, rmse, blocks, status, iterations, rank, evaluations, at_bound, mc, fixed)
        integer, intent(in) :: kind, limit
        integer, intent(in), optional :: mc(2)
        real(dp), intent(in), optional :: fixed(:)       ! appended to the parameters, not fitted
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3), start(:), lo(:), hi(:)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: xfit(:), rmse, blocks(3)
        integer, intent(out) :: status, iterations, rank, evaluations
        logical, intent(out) :: at_bound
        real(dp) :: width(size(start)), base(size(start)), x(size(start)), z(size(start)), gradient(size(start)), &
            projected(size(start)), delta(size(start))
        real(dp) :: a(size(start),size(start)), normal(size(start),size(start)), cost, trial_cost, lambda
        real(dp), allocatable :: r(:), rnew(:), jac(:,:)
        real(dp) :: history(0:limit)
        integer :: n, i, j, trial, np
        logical :: ok, accepted, converged, logscale(size(start)), feller, last_valid

        np = size(start)
        xfit = ieee_value(0.0_dp, ieee_quiet_nan)
        rmse = xfit(1)
        blocks = xfit(1)
        status = qf_invalid
        iterations = 0
        rank = 0
        evaluations = 0
        at_bound = .false.
        if (.not. all(ieee_is_finite([start, weights]))) return
        if (any(lo >= hi) .or. any(start < lo) .or. any(start > hi)) return
        if (any(weights < 0) .or. all(weights == 0)) return
        if (size(futures_price) /= size(futures_maturity)) return
        if (limit < 1 .or. limit > 1000) return
        n = row_count(spx, futures_maturity, vix)
        if (n < np) return
        ! The 3/2 fit moves v0, kappa, theta and epsilon on a log scale (when their
        ! lower bounds are positive): the data mostly fix kappa*theta, and that
        ! valley is a straight line in (ln kappa, ln theta). The 4/2 fit does the
        ! same for its positive parameters, all but rho, and so does SVVJ.
        logscale = .false.
        if (kind == three_halves_kind .or. kind == sz_kind) logscale(1:4) = lo(1:4) > 0
        if (kind == quintic_kind) logscale(3:9) = lo(3:9) > 0
        if (kind == pdv_kind) then
            logscale(1) = lo(1) > 0
            logscale([4, 5, 7, 8]) = lo([4, 5, 7, 8]) > 0
            if (np == 11) logscale(11) = lo(11) > 0
        end if
        if (kind == bergomi_kind) then
            logscale(1) = lo(1) > 0
            logscale(3:4) = lo(3:4) > 0
            logscale(8:10) = lo(8:10) > 0
        end if
        if (kind == qrh_kind) logscale([3, 5, 7]) = lo([3, 5, 7]) > 0
        if (kind == rbergomi_kind) logscale(3:6) = lo(3:6) > 0
        if (kind == lrh_kind) logscale(3:6) = lo(3:6) > 0
        if (kind == dmr_kind .or. kind == ck_kind .or. kind == garch_nag_kind .or. kind == garch_hn_kind .or. kind == garch_rg_kind) &
            logscale = lo > 0
        if (kind == four_two_kind .or. kind == svvj_kind) then
            logscale(1:4) = lo(1:4) > 0
            logscale(6:7) = lo(6:7) > 0
        end if
        if (kind == svvj_kind .and. np == 10) logscale(10) = lo(10) > 0     ! SVCJ delta_j
        where (logscale)
            base = log(lo)
            width = log(hi) - log(lo)
            x = (log(start) - base)/width
        elsewhere
            base = lo
            width = hi - lo
            x = (start - lo)/width
        end where
        ! 4/2 with b > 0 needs 2 kappa theta > sigma^2 (Feller) and
        ! 2(kappa theta + rho sigma b) > sigma^2 (martingale; the stricter one
        ! when rho < 0). sigma's unit coordinate spans [lo, min(hi, cap)], with
        ! cap the largest sigma meeting both, so the boundary is the face
        ! x(4) = 1 rather than a cliff of invalid trial points.
        feller = kind == four_two_kind
        if (feller) x(4) = sigma_unit(start(4), sigma_cap(start))
        x = min(1.0_dp, max(0.0_dp, x))
        allocate(r(n), rnew(n), jac(n, np))

        status = qf_no_convergence
        call residuals(param(x), r, blocks, ok, evaluations)
        if (.not. ok) return
        cost = 0.5_dp*dot_product(r, r)
        history(0) = cost
        lambda = 1.0e-3_dp
        converged = .false.
        do i = 1, limit
            call jacobian(x, r, jac, ok, evaluations)
            if (.not. ok) exit
            gradient = matmul(transpose(jac), r)
            normal = matmul(transpose(jac), jac)
            projected = gradient
            do j = 1, np
                if (x(j) <= 1.0e-10_dp .and. gradient(j) > 0) projected(j) = 0
                if (x(j) >= 1 - 1.0e-10_dp .and. gradient(j) < 0) projected(j) = 0
            end do
            if (sqrt(2*cost/n) < 1.0e-12_dp .or. &
                maxval(abs(projected)) < max(1.0e-16_dp, 1.0e-7_dp*sqrt(2*cost*maxval(abs(normal))))) then
                converged = .true.
                exit
            end if
            accepted = .false.
            last_valid = .false.
            do trial = 1, 16
                a = normal
                delta = -gradient
                do j = 1, np
                    a(j,j) = a(j,j) + lambda*max(normal(j,j), 1.0e-12_dp)
                    if (projected(j) /= 0 .or. gradient(j) == 0) cycle
                    a(j,:) = 0          ! active outward bound: freeze this coordinate
                    a(:,j) = 0
                    a(j,j) = 1
                    delta(j) = 0
                end do
                call solve(a, delta, ok)
                if (ok) then
                    z = min(1.0_dp, max(0.0_dp, x + delta))
                    last_valid = .false.
                    if (any(z /= x)) then
                        call residuals(param(z), rnew, blocks, ok, evaluations)
                        last_valid = ok
                        if (ok) then
                            trial_cost = 0.5_dp*dot_product(rnew, rnew)
                            if (trial_cost < cost) then
                                accepted = .true.
                                exit
                            end if
                        end if
                    end if
                end if
                lambda = min(1.0e16_dp, lambda*8)
            end do
            if (.not. accepted) then
                ! No descent step left: a minimum to working precision, or the fit is
                ! down to the pricers' noise (prices move by ~1e-11 of spot). When
                ! even a step damped by lambda >= 1e10 prices fine but does not
                ! lower the cost, the gradient is noise. (A trial that fails to
                ! price is no evidence of a minimum.)
                converged = maxval(abs(projected)) < 1.0e-6_dp*sqrt(max(2*cost*maxval(abs(normal)), tiny(1.0_dp))) &
                    .or. sqrt(2*cost/n) < 1.0e-9_dp .or. (lambda >= 1.0e10_dp .and. last_valid)
                exit
            end if
            iterations = iterations + 1
            x = z
            r = rnew
            cost = trial_cost
            history(iterations) = cost
            lambda = max(1.0e-12_dp, lambda*0.25_dp)
            ! Stagnation: five accepted steps that together lower the cost by less
            ! than 1e-5 of itself (the RMSE by 5e-6) count as convergence. The
            ! pricers' noise keeps the gradient test from firing at such points.
            if (iterations >= 5) then
                if (history(iterations - 5) - cost <= 1.0e-5_dp*cost) then
                    converged = .true.
                    exit
                end if
            end if
        end do
        xfit = param(x)
        call residuals(xfit, r, blocks, ok, evaluations, report=.true.)
        rmse = sqrt(2*cost/n)
        at_bound = any(x <= 1.0e-8_dp .or. x >= 1 - 1.0e-8_dp)
        call jacobian(x, r, jac, ok, evaluations)
        if (ok) rank = jacobian_rank(jac)
        if (converged) then
            status = qf_ok
            if (rank < np) status = qf_ill_conditioned
        end if
    contains
        ! Unit-box coordinates to model parameters; bounds map exactly.
        pure function param(u) result(theta)
            real(dp), intent(in) :: u(:)
            real(dp) :: theta(size(u)), cap

            where (logscale)
                theta = min(hi, max(lo, exp(base + width*u)))
            elsewhere
                theta = base + width*u
            end where
            if (feller) then
                cap = sigma_cap(theta)
                if (cap <= lo(4)) then
                    theta(4) = lo(4)             ! no valid sigma: the model is rejected
                else if (logscale(4)) then
                    theta(4) = min(cap, exp(log(lo(4)) + u(4)*(log(cap) - log(lo(4)))))
                else
                    theta(4) = lo(4) + u(4)*(cap - lo(4))
                end if
            end if
        end function param

        ! Largest valid sigma given kappa, theta, rho and b (theta(2), (3), (5), (7)).
        pure real(dp) function sigma_cap(p) result(cap)
            real(dp), intent(in) :: p(:)
            real(dp) :: kt, rb

            kt = p(2)*p(3)
            rb = p(5)*p(7)
            cap = min(hi(4), (1 - 1.0e-9_dp)*min(sqrt(2*kt), rb + sqrt(rb*rb + 2*kt)))
        end function sigma_cap

        pure real(dp) function sigma_unit(sigma, cap) result(u)
            real(dp), intent(in) :: sigma, cap

            u = 1
            if (cap <= lo(4)) return
            if (logscale(4)) then
                u = (log(sigma) - log(lo(4)))/(log(cap) - log(lo(4)))
            else
                u = (sigma - lo(4))/(cap - lo(4))
            end if
        end function sigma_unit

        ! Fitting evaluations skip zero-weight blocks; the final report prices them.
        pure subroutine residuals(theta, res, block_rmse, success, calls, report)
            real(dp), intent(in) :: theta(:)
            real(dp), intent(out) :: res(:), block_rmse(3)
            logical, intent(out) :: success
            integer, intent(inout) :: calls
            logical, intent(in), optional :: report
            logical :: skip

            calls = calls + 1
            skip = .true.
            if (present(report)) skip = .not. report
            if (present(fixed)) then
                call block_residuals(kind, [theta, fixed], spx, futures_maturity, futures_price, vix, weights, &
                    res, block_rmse, success, skip, mc)
            else
                call block_residuals(kind, theta, spx, futures_maturity, futures_price, vix, weights, res, &
                    block_rmse, success, skip, mc)
            end if
        end subroutine residuals

        ! Central differences on the unit box (one-sided at a bound or at the edge
        ! of the valid set). The 2*np
        ! residual evaluations are independent; built with OpenMP they run in
        ! parallel (every pricer is pure).
        subroutine jacobian(xc, rc, jc, success, calls)
            real(dp), intent(in) :: xc(:), rc(:)
            real(dp), intent(out) :: jc(:,:)
            logical, intent(out) :: success
            integer, intent(inout) :: calls
            real(dp) :: points(size(xc), 2*size(xc)), b3(3)
            real(dp), allocatable :: y(:,:)
            logical :: good(2*size(xc))
            integer :: k, count, np

            np = size(xc)
            do k = 1, np
                points(:,k) = xc
                points(:,np+k) = xc
                points(k,k) = min(1.0_dp, xc(k) + 1.0e-5_dp)
                points(k,np+k) = max(0.0_dp, xc(k) - 1.0e-5_dp)
            end do
            allocate(y(size(rc), 2*np))
            !$omp parallel do schedule(dynamic) private(b3, count)
            do k = 1, 2*np
                count = 0
                call residuals(param(points(:,k)), y(:,k), b3, good(k), count)
            end do
            !$omp end parallel do
            calls = calls + 2*np
            ! A point that leaves the valid set (the 4/2 Feller and martingale
            ! conditions cut through the box) falls back to a one-sided difference
            ! from the centre.
            success = .false.
            do k = 1, np
                if (good(k) .and. good(np+k)) then
                    jc(:,k) = (y(:,k) - y(:,np+k))/(points(k,k) - points(k,np+k))
                else if (good(k) .and. points(k,k) > xc(k)) then
                    jc(:,k) = (y(:,k) - rc)/(points(k,k) - xc(k))
                else if (good(np+k) .and. points(k,np+k) < xc(k)) then
                    jc(:,k) = (rc - y(:,np+k))/(xc(k) - points(k,np+k))
                else
                    return
                end if
            end do
            success = .true.
        end subroutine jacobian
    end subroutine fit_core

    ! Weighted residuals for one parameter set, and unweighted RMSE per block
    ! (NaN for an empty block). Rows: SPX slices, then futures, then VIX slices.
    pure subroutine heston_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok)
        type(heston_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(heston_kind, heston_vector(model), spx, futures_maturity, futures_price, vix, &
            weights, res, block_rmse, ok)
    end subroutine heston_spx_vix_residuals

    pure subroutine three_halves_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok)
        type(three_halves_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(three_halves_kind, three_halves_vector(model), spx, futures_maturity, futures_price, &
            vix, weights, res, block_rmse, ok)
    end subroutine three_halves_spx_vix_residuals

    pure subroutine bergomi2f_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, paths, steps_per_year)
        type(bergomi2f_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        integer, intent(in), optional :: paths, steps_per_year
        integer :: mc(2)

        mc = [quintic_default_paths, quintic_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        call block_residuals(bergomi_kind, bergomi2f_vector(model), spx, futures_maturity, futures_price, vix, &
            weights, res, block_rmse, ok, mc=mc)
    end subroutine bergomi2f_spx_vix_residuals

    ! Residuals for a DMR model; Monte Carlo settings as fit_dmr_spx_vix.
    pure subroutine dmr_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, paths, steps_per_year)
        type(dmr_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        integer, intent(in), optional :: paths, steps_per_year
        integer :: mc(2)
        real(dp) :: ones(12)

        mc = [dmr_default_paths, dmr_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        ones = 1
        call block_residuals(dmr_kind, [ones, dmr_vector(model)], spx, futures_maturity, futures_price, vix, &
            weights, res, block_rmse, ok, mc=mc)
    end subroutine dmr_spx_vix_residuals

    ! Residuals for a Cont-Kokholm model; paths and reference_intensity (of
    ! the variance jumps, default lambda_j) as in ck_price_strip.
    pure subroutine ck_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, paths, reference_intensity)
        type(ck_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        integer, intent(in), optional :: paths
        real(dp), intent(in), optional :: reference_intensity
        integer :: mc(2)
        real(dp) :: ones(11), lref

        mc = [ck_default_paths, 1]
        if (present(paths)) mc(1) = paths
        lref = model%lambda_j
        if (present(reference_intensity)) lref = reference_intensity
        ones = 1
        call block_residuals(ck_kind, [ones, ck_vector(model), lref], spx, futures_maturity, futures_price, vix, &
            weights, res, block_rmse, ok, mc=mc)
    end subroutine ck_spx_vix_residuals

    ! Residuals for a PDV model (its full state); Monte Carlo settings as
    ! fit_pdv_spx_vix.
    pure subroutine pdv_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, paths, steps_per_year)
        type(pdv_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        integer, intent(in), optional :: paths, steps_per_year
        integer :: mc(2)

        mc = [pdv_default_paths, pdv_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        call block_residuals(pdv_kind, [x9(model), model%r10, model%r11, model%r20, &
            model%r21, model%sigma_min, model%sigma_max], &
            spx, futures_maturity, futures_price, vix, weights, res, block_rmse, ok, mc=mc)
    contains
        pure function x9(m) result(v)
            type(pdv_parameters), intent(in) :: m
            real(dp) :: v(9), w(11)

            w = pdv_vector(m)
            v = w(1:9)
        end function x9
    end subroutine pdv_spx_vix_residuals

    ! Residuals for a quadratic rough Heston model; Monte Carlo settings as
    ! fit_qrh_spx_vix.
    pure subroutine qrh_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, paths, steps_per_year)
        type(qrh_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        integer, intent(in), optional :: paths, steps_per_year
        integer :: mc(2)

        mc = [qrh_default_paths, qrh_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        call block_residuals(qrh_kind, qrh_vector(model), spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, mc=mc)
    end subroutine qrh_spx_vix_residuals

    ! Residuals for a rough Bergomi model; Monte Carlo settings as
    ! fit_rbergomi_spx_vix.
    pure subroutine rbergomi_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, paths, steps_per_year)
        type(rbergomi_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        integer, intent(in), optional :: paths, steps_per_year
        integer :: mc(2)

        mc = [rbergomi_default_paths, rbergomi_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        call block_residuals(rbergomi_kind, rbergomi_vector(model), spx, futures_maturity, futures_price, vix, &
            weights, res, block_rmse, ok, mc=mc)
    end subroutine rbergomi_spx_vix_residuals

    ! Residuals for a lifted rough Heston model.
    pure subroutine lrh_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok)
        type(lrh_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(lrh_kind, lrh_vector(model), spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok)
    end subroutine lrh_spx_vix_residuals

    pure subroutine quintic_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, paths, steps_per_year)
        type(quintic_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        integer, intent(in), optional :: paths, steps_per_year
        integer :: mc(2)
        type(quintic_parameters) :: m

        ! a1 = 1 in the fit's parameterization: rescale p (g0 absorbs the scale).
        m = model
        ok = .false.
        if (m%a1 == 0) return
        m%a0 = m%a0/m%a1
        m%a3 = m%a3/m%a1
        m%a5 = m%a5/m%a1
        m%a1 = 1
        mc = [quintic_default_paths, quintic_default_steps]
        if (present(paths)) mc(1) = paths
        if (present(steps_per_year)) mc(2) = steps_per_year
        call block_residuals(quintic_kind, quintic_vector(m), spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok, mc=mc)
    end subroutine quintic_spx_vix_residuals

    pure subroutine sz_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok)
        type(sz_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(sz_kind, sz_vector(model), spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok)
    end subroutine sz_spx_vix_residuals

    pure subroutine four_two_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok)
        type(four_two_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(four_two_kind, four_two_vector(model), spx, futures_maturity, futures_price, &
            vix, weights, res, block_rmse, ok)
    end subroutine four_two_spx_vix_residuals

    pure subroutine svvj_spx_vix_residuals(model, spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok)
        type(svvj_parameters), intent(in) :: model
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok

        call block_residuals(svvj_kind, svcj_vector(model), spx, futures_maturity, futures_price, vix, weights, &
            res, block_rmse, ok)
    end subroutine svvj_spx_vix_residuals

    ! A block with zero weight is left out of the fit: with skip_unweighted it is
    ! not priced at all (its RMSE is NaN), and otherwise a pricing failure in it
    ! makes only its RMSE NaN. Its rows of res are zero either way.
    pure subroutine block_residuals(kind, theta, spx, futures_maturity, futures_price, vix, weights, res, &
            block_rmse, ok, skip_unweighted, mc)
        integer, intent(in) :: kind
        integer, intent(in), optional :: mc(2)
        real(dp), intent(in) :: theta(:)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:), futures_price(:), weights(3)
        type(vix_option_slice), intent(in) :: vix(:)
        real(dp), intent(out) :: res(:), block_rmse(3)
        logical, intent(out) :: ok
        logical, intent(in), optional :: skip_unweighted
        type(heston_parameters) :: hm
        type(three_halves_parameters) :: tm
        type(four_two_parameters) :: fm
        type(svvj_parameters) :: sm
        type(sz_parameters) :: zm
        type(quintic_parameters) :: qm
        type(bergomi2f_parameters) :: bm
        type(pdv_parameters) :: pm
        type(qrh_parameters) :: rm
        type(rbergomi_parameters) :: gm
        type(lrh_parameters) :: lm
        type(dmr_parameters) :: dm
        type(ck_parameters) :: km
        type(garch_q_parameters) :: wm
        real(dp) :: kref
        integer :: mcs(2)
        real(dp), allocatable :: price(:), slice_future(:), vix_res(:)
        real(dp) :: ss(3), e, fut
        integer :: i, j, m, off, counts(3)
        logical :: good, need(3), failed(3)

        ok = .false.
        res = ieee_value(0.0_dp, ieee_quiet_nan)
        block_rmse = ieee_value(0.0_dp, ieee_quiet_nan)
        hm = heston_parameters(theta(1), theta(2), theta(3), theta(4), theta(5))
        tm = three_halves_parameters(theta(1), theta(2), theta(3), theta(4), theta(5))
        if (kind == three_halves_kind) then
            if (.not. three_halves_valid(tm)) return
        end if
        if (kind == four_two_kind) then
            if (size(theta) /= 7) return
            fm = four_two_parameters(theta(1), theta(2), theta(3), theta(4), theta(5), theta(6), theta(7))
            if (.not. four_two_valid(fm)) return
        end if
        if (kind == sz_kind) then
            zm = sz_parameters(theta(1), theta(2), theta(3), theta(4), theta(5))
            if (.not. sz_valid(zm)) return
        end if
        if (kind == quintic_kind) then
            if (size(theta) /= 9) return
            qm = quintic_model(theta)
            if (.not. quintic_valid(qm)) return
        end if
        if (kind == bergomi_kind) then
            if (size(theta) /= 10) return
            bm = bergomi2f_model(theta)
            if (.not. bergomi2f_valid(bm)) return
        end if
        if (kind == pdv_kind) then
            ! 13 values: the nine, a flat state (r1, r2), sigma_min, sigma_max;
            ! 15: the nine, the state R1,0 R1,1 R2,0 R2,1, sigma_min, sigma_max.
            if (size(theta) /= 13 .and. size(theta) /= 15) return
            pm = pdv_model(theta)
            if (.not. pdv_valid(pm)) return
        end if
        if (kind == qrh_kind) then
            ! Nine values: the eight and the number of factors.
            if (size(theta) /= 9) return
            rm = qrh_model(theta)
            if (.not. qrh_valid(rm)) return
        end if
        mcs = [quintic_default_paths, quintic_default_steps]
        if (kind == pdv_kind) mcs = [pdv_default_paths, pdv_default_steps]
        if (kind == qrh_kind) mcs = [qrh_default_paths, qrh_default_steps]
        if (kind == rbergomi_kind) then
            ! Seven values: the six and the number of factors.
            if (size(theta) /= 7) return
            gm = rbergomi_model(theta)
            if (.not. rbergomi_valid(gm)) return
            mcs = [rbergomi_default_paths, rbergomi_default_steps]
        end if
        if (kind == lrh_kind) then
            ! Seven values: the six and the number of factors.
            if (size(theta) /= 7) return
            lm = lrh_model(theta)
            if (.not. lrh_valid(lm)) return
        end if
        if (kind == dmr_kind) then
            ! The free values, then a mask of held parameters (1 held) and the
            ! twelve full values: see dmr_full.
            if (size(theta) < 24 .or. size(theta) > 36) return
            dm = dmr_model(dmr_full(theta))
            if (.not. dmr_valid(dm)) return
            mcs = [dmr_default_paths, dmr_default_steps]
        end if
        if (kind == garch_nag_kind .or. kind == garch_hn_kind .or. kind == garch_rg_kind) then
            ! The free values, a mask of held parameters (1 held) and the
            ! eight full values.
            if (size(theta) < 2*garch_q_np + 1 .or. size(theta) > 3*garch_q_np) return
            if (kind == garch_rg_kind) then
                wm = garch_q_model(garch_rg, garch_full(theta))
            else
                wm = garch_q_model(merge(garch_nagarch, garch_hn, kind == garch_nag_kind), garch_full(theta))
            end if
            if (.not. garch_q_valid(wm)) return
            mcs = [garch_default_paths, 252]
        end if
        if (kind == ck_kind) then
            ! The free values, a mask of held parameters, the eleven full
            ! values and the reference jump intensity: see ck_full.
            if (size(theta) < 23 .or. size(theta) > 34) return
            km = ck_model(ck_full(theta))
            if (.not. ck_valid(km)) return
            kref = theta(size(theta))
            mcs = [ck_default_paths, 1]
        end if
        if (present(mc)) mcs = mc
        if (kind == svvj_kind) then
            ! Seven values for SVVJ, ten for SVCJ.
            if (size(theta) == 7) then
                sm = svvj_parameters(theta(1), theta(2), theta(3), theta(4), theta(5), theta(6), theta(7))
            else if (size(theta) == 10) then
                sm = svvj_parameters(theta(1), theta(2), theta(3), theta(4), theta(5), theta(6), theta(7), &
                    theta(8), theta(9), theta(10))
            else
                return
            end if
            if (.not. svvj_valid(sm)) return
        end if
        need = .true.
        if (present(skip_unweighted)) then
            if (skip_unweighted) need = weights /= 0
        end if
        failed = .not. need
        ss = 0
        counts = 0
        off = 0
        do i = 1, size(spx)
            m = size(spx(i)%strike)
            if (failed(1)) then
                res(off+1:off+m) = 0
                off = off + m
                cycle
            end if
            allocate(price(m))
            call spx_prices(spx(i), price, good)
            if (.not. good) then
                if (weights(1) /= 0) return
                failed(1) = .true.
                res(off+1:off+m) = 0
                off = off + m
                deallocate(price)
                cycle
            end if
            do j = 1, m
                e = (price(j) - spx(i)%price(j))/spx(i)%spot
                if (allocated(spx(i)%weight)) e = e*spx(i)%weight(j)
                ss(1) = ss(1) + e*e
                res(off + j) = weights(1)*e
            end do
            counts(1) = counts(1) + m
            off = off + m
            deallocate(price)
        end do
        ! VIX options first: under 3/2, 4/2 and SVVJ each option strip also returns its expiry's
        ! futures price, from the same VIX table, so a future on a quoted option
        ! expiry costs nothing extra. Residual rows keep their order.
        allocate(slice_future(size(vix)))
        slice_future = ieee_value(0.0_dp, ieee_quiet_nan)
        allocate(vix_res(sum([(size(vix(i)%strike), i = 1, size(vix))])))
        vix_res = 0
        j = 0
        do i = 1, size(vix)
            m = size(vix(i)%strike)
            if (.not. failed(3)) then
                allocate(price(m))
                call vix_prices(vix(i), price, slice_future(i), good)
                if (good) then
                    vix_res(j+1:j+m) = (price - vix(i)%price)/vix(i)%futures
                else
                    if (weights(3) /= 0) return
                    failed(3) = .true.
                    slice_future = ieee_value(0.0_dp, ieee_quiet_nan)
                end if
                deallocate(price)
            end if
            j = j + m
        end do
        do i = 1, size(futures_maturity)
            if (failed(2)) then
                res(off + i) = 0
                cycle
            end if
            good = .false.
            if (kind /= heston_kind) then
                do j = 1, size(vix)
                    if (vix(j)%maturity == futures_maturity(i) .and. ieee_is_finite(slice_future(j))) then
                        fut = slice_future(j)
                        good = .true.
                        exit
                    end if
                end do
            end if
            if (.not. good) call futures_value(futures_maturity(i), fut, good)
            if (.not. good) then
                if (weights(2) /= 0) return
                failed(2) = .true.
                res(off + i) = 0
                cycle
            end if
            e = (fut - futures_price(i))/futures_price(i)
            ss(2) = ss(2) + e*e
            res(off + i) = weights(2)*e
        end do
        counts(2) = size(futures_maturity)
        off = off + size(futures_maturity)
        do j = 1, size(vix_res)
            e = vix_res(j)
            ss(3) = ss(3) + e*e
            res(off + j) = weights(3)*e
        end do
        counts(3) = size(vix_res)
        off = off + size(vix_res)
        where (counts > 0 .and. .not. failed) block_rmse = sqrt(ss/max(counts, 1))
        ok = .true.
    contains
        pure subroutine spx_prices(s, p, success)
            type(heston_price_slice), intent(in) :: s
            real(dp), intent(out) :: p(:)
            logical, intent(out) :: success
            type(heston_result) :: hv(size(p))
            type(three_halves_result) :: tv(size(p))
            type(four_two_result) :: fv(size(p))
            type(svvj_result) :: sv(size(p))
            type(sz_result) :: zv(size(p))
            type(quintic_result) :: qv(size(p))
            type(bergomi2f_result) :: bv(size(p))
            type(pdv_result) :: pv(size(p))
            type(qrh_result) :: rv(size(p))
            type(rbergomi_result) :: gv(size(p))
            type(lrh_result) :: lv(size(p))
            type(dmr_result) :: dv(size(p))
            type(ck_result) :: kv(size(p))
            type(garch_q_result) :: wv(size(p))
            integer :: nf, calls
            integer(int64) :: ne

            if (kind == heston_kind) then
                ! COS tolerance 1e-9, as in qf_heston_calibration.
                call heston_cos_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, hm, hv, &
                    ne, nf, 1.0e-9_dp)
                if (any(hv%status /= qf_ok)) call heston_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, &
                    s%dividend_yield, hm, hv, ne, nf, 1.0e-11_dp)
                success = all(hv%status == qf_ok)
                p = hv%price
            else if (kind == three_halves_kind) then
                call three_halves_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, tm, &
                    tv, calls, 1.0e-9_dp)
                success = all(tv%status == qf_ok)
                p = tv%price
            else if (kind == four_two_kind) then
                call four_two_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, fm, &
                    fv, calls, 1.0e-9_dp)
                success = all(fv%status == qf_ok)
                p = fv%price
            else if (kind == ck_kind) then
                call ck_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, km, kv, &
                    mcs(1), reference_intensity=kref)
                success = all(kv%status == qf_ok)
                p = kv%price
            else if (kind == dmr_kind) then
                call dmr_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, dm, dv, &
                    mcs(1), mcs(2))
                success = all(dv%status == qf_ok)
                p = dv%price
            else if (kind == lrh_kind) then
                call lrh_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, lm, lv)
                success = all(lv%status == qf_ok)
                p = lv%price
            else if (kind == rbergomi_kind) then
                call rbergomi_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, gm, gv, &
                    mcs(1), mcs(2))
                success = all(gv%status == qf_ok)
                p = gv%price
            else if (kind == qrh_kind) then
                call qrh_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, rm, rv, &
                    mcs(1), mcs(2))
                success = all(rv%status == qf_ok)
                p = rv%price
            else if (kind == pdv_kind) then
                call pdv_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, pm, pv, &
                    mcs(1), mcs(2))
                success = all(pv%status == qf_ok)
                p = pv%price
            else if (kind == garch_nag_kind .or. kind == garch_hn_kind .or. kind == garch_rg_kind) then
                call garch_q_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, wm, wv, &
                    mcs(1))
                success = all(wv%status == qf_ok)
                p = wv%price
            else if (kind == bergomi_kind) then
                call bergomi2f_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, bm, bv, &
                    mcs(1), mcs(2))
                success = all(bv%status == qf_ok)
                p = bv%price
            else if (kind == quintic_kind) then
                call quintic_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, qm, qv, &
                    mcs(1), mcs(2))
                success = all(qv%status == qf_ok)
                p = qv%price
            else if (kind == sz_kind) then
                call sz_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, zm, zv, calls, &
                    1.0e-9_dp)
                success = all(zv%status == qf_ok)
                p = zv%price
            else
                call svvj_price_strip(s%side, s%spot, s%strike, s%maturity, s%rate, s%dividend_yield, sm, &
                    sv, calls, 1.0e-9_dp)
                success = all(sv%status == qf_ok)
                p = sv%price
            end if
        end subroutine spx_prices

        pure subroutine futures_value(t, value, success)
            real(dp), intent(in) :: t
            real(dp), intent(out) :: value
            logical, intent(out) :: success
            type(heston_vix_future_result) :: hf
            type(three_halves_vix_future_result) :: tf
            type(four_two_vix_future_result) :: ff
            type(svvj_vix_future_result) :: sf
            type(sz_vix_result) :: zf
            type(quintic_vix_result) :: qf
            type(bergomi2f_vix_result) :: bf
            type(pdv_vix_result) :: pf
            type(qrh_vix_result) :: rf
            type(rbergomi_vix_result) :: gf
            type(lrh_vix_result) :: lf
            type(dmr_vix_result) :: df
            type(ck_vix_result) :: kf
            type(garch_q_vix_result) :: wf

            if (kind == heston_kind) then
                hf = heston_vix_future(hm, t)
                success = hf%status == qf_ok
                value = hf%price
            else if (kind == three_halves_kind) then
                tf = three_halves_vix_future(tm, t)
                success = tf%status == qf_ok
                value = tf%price
            else if (kind == four_two_kind) then
                ff = four_two_vix_future(fm, t)
                success = ff%status == qf_ok
                value = ff%price
            else if (kind == ck_kind) then
                kf = ck_vix_future(km, t)
                success = kf%status == qf_ok
                value = kf%future
            else if (kind == dmr_kind) then
                df = dmr_vix_future(dm, t, paths=mcs(1), steps_per_year=mcs(2))
                success = df%status == qf_ok
                value = df%future
            else if (kind == lrh_kind) then
                lf = lrh_vix_future(lm, t)
                success = lf%status == qf_ok
                value = lf%future
            else if (kind == rbergomi_kind) then
                gf = rbergomi_vix_future(gm, t, paths=mcs(1))
                success = gf%status == qf_ok
                value = gf%future
            else if (kind == qrh_kind) then
                rf = qrh_vix_future(rm, t, paths=mcs(1), steps_per_year=mcs(2))
                success = rf%status == qf_ok
                value = rf%future
            else if (kind == pdv_kind) then
                pf = pdv_vix_future(pm, t, paths=mcs(1), steps_per_year=mcs(2))
                success = pf%status == qf_ok
                value = pf%future
            else if (kind == garch_nag_kind .or. kind == garch_hn_kind .or. kind == garch_rg_kind) then
                wf = garch_q_vix_future(wm, t, paths=mcs(1))
                success = wf%status == qf_ok
                value = wf%future
            else if (kind == bergomi_kind) then
                bf = bergomi2f_vix_future(bm, t)
                success = bf%status == qf_ok
                value = bf%future
            else if (kind == quintic_kind) then
                qf = quintic_vix_future(qm, t)
                success = qf%status == qf_ok
                value = qf%future
            else if (kind == sz_kind) then
                zf = sz_vix_future(zm, t)
                success = zf%status == qf_ok
                value = zf%future
            else
                sf = svvj_vix_future(sm, t)
                success = sf%status == qf_ok
                value = sf%price
            end if
        end subroutine futures_value

        pure subroutine vix_prices(s, p, fut_price, success)
            type(vix_option_slice), intent(in) :: s
            real(dp), intent(out) :: p(:), fut_price
            logical, intent(out) :: success
            type(heston_vix_option_result) :: ho(size(p))
            type(three_halves_vix_option_result) :: to(size(p))
            type(four_two_vix_option_result) :: fo(size(p))
            type(svvj_vix_option_result) :: so(size(p))
            type(sz_vix_result) :: zo(size(p))
            type(quintic_vix_result) :: qo(size(p))
            type(bergomi2f_vix_result) :: bo(size(p))
            type(pdv_vix_result) :: po(size(p))
            type(qrh_vix_result) :: ro(size(p))
            type(rbergomi_vix_result) :: go(size(p))
            type(lrh_vix_result) :: lw(size(p))
            type(dmr_vix_result) :: dw(size(p))
            type(garch_q_vix_result) :: ww(size(p))
            type(ck_vix_result) :: kw(size(p))

            if (kind == heston_kind) then
                call heston_vix_option_strip(s%side, hm, s%strike, s%maturity, s%rate, ho)
                success = all(ho%status == qf_ok)
                p = ho%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = ho(1)%futures
            else if (kind == three_halves_kind) then
                call three_halves_vix_option_strip(s%side, tm, s%strike, s%maturity, s%rate, to)
                success = all(to%status == qf_ok)
                p = to%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = to(1)%futures
            else if (kind == four_two_kind) then
                call four_two_vix_option_strip(s%side, fm, s%strike, s%maturity, s%rate, fo)
                success = all(fo%status == qf_ok)
                p = fo%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = fo(1)%futures
            else if (kind == ck_kind) then
                call ck_vix_option_strip(s%side, km, s%strike, s%maturity, s%rate, kw)
                success = all(kw%status == qf_ok)
                p = kw%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = kw(1)%future
            else if (kind == dmr_kind) then
                call dmr_vix_option_strip(s%side, dm, s%strike, s%maturity, s%rate, dw, paths=mcs(1), &
                    steps_per_year=mcs(2))
                success = all(dw%status == qf_ok)
                p = dw%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = dw(1)%future
            else if (kind == lrh_kind) then
                call lrh_vix_option_strip(s%side, lm, s%strike, s%maturity, s%rate, lw)
                success = all(lw%status == qf_ok)
                p = lw%price
                ! Futures come from lrh_vix_future (Laplace, cheap and more
                ! accurate than the strip's COS future), not from the strip.
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
            else if (kind == rbergomi_kind) then
                call rbergomi_vix_option_strip(s%side, gm, s%strike, s%maturity, s%rate, go, paths=mcs(1))
                success = all(go%status == qf_ok)
                p = go%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = go(1)%future
            else if (kind == qrh_kind) then
                call qrh_vix_option_strip(s%side, rm, s%strike, s%maturity, s%rate, ro, paths=mcs(1), &
                    steps_per_year=mcs(2))
                success = all(ro%status == qf_ok)
                p = ro%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = ro(1)%future
            else if (kind == pdv_kind) then
                call pdv_vix_option_strip(s%side, pm, s%strike, s%maturity, s%rate, po, paths=mcs(1), &
                    steps_per_year=mcs(2))
                success = all(po%status == qf_ok)
                p = po%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = po(1)%future
            else if (kind == garch_nag_kind .or. kind == garch_hn_kind .or. kind == garch_rg_kind) then
                call garch_q_vix_option_strip(s%side, wm, s%strike, s%maturity, s%rate, ww, paths=mcs(1))
                success = all(ww%status == qf_ok)
                p = ww%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = ww(1)%future
            else if (kind == bergomi_kind) then
                call bergomi2f_vix_option_strip(s%side, bm, s%strike, s%maturity, s%rate, bo)
                success = all(bo%status == qf_ok)
                p = bo%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = bo(1)%future
            else if (kind == quintic_kind) then
                call quintic_vix_option_strip(s%side, qm, s%strike, s%maturity, s%rate, qo)
                success = all(qo%status == qf_ok)
                p = qo%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = qo(1)%future
            else if (kind == sz_kind) then
                call sz_vix_option_strip(s%side, zm, s%strike, s%maturity, s%rate, zo)
                success = all(zo%status == qf_ok)
                p = zo%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = zo(1)%future
            else
                call svvj_vix_option_strip(s%side, sm, s%strike, s%maturity, s%rate, so)
                success = all(so%status == qf_ok)
                p = so%price
                fut_price = ieee_value(0.0_dp, ieee_quiet_nan)
                if (size(p) > 0) fut_price = so(1)%futures
            end if
        end subroutine vix_prices
    end subroutine block_residuals

    pure integer function row_count(spx, futures_maturity, vix) result(n)
        type(heston_price_slice), intent(in) :: spx(:)
        real(dp), intent(in) :: futures_maturity(:)
        type(vix_option_slice), intent(in) :: vix(:)
        integer :: i

        n = size(futures_maturity)
        do i = 1, size(spx)
            if (.not. allocated(spx(i)%strike) .or. .not. allocated(spx(i)%price) .or. &
                .not. allocated(spx(i)%side)) then
                n = -1
                return
            end if
            if (size(spx(i)%price) /= size(spx(i)%strike) .or. size(spx(i)%side) /= size(spx(i)%strike)) then
                n = -1
                return
            end if
            n = n + size(spx(i)%strike)
        end do
        do i = 1, size(vix)
            if (.not. allocated(vix(i)%strike) .or. .not. allocated(vix(i)%price) .or. &
                .not. allocated(vix(i)%side)) then
                n = -1
                return
            end if
            if (size(vix(i)%price) /= size(vix(i)%strike) .or. size(vix(i)%side) /= size(vix(i)%strike) .or. &
                .not. (vix(i)%futures > 0)) then
                n = -1
                return
            end if
            n = n + size(vix(i)%strike)
        end do
    end function row_count

    pure function heston_vector(p) result(x)
        type(heston_parameters), intent(in) :: p
        real(dp) :: x(5)

        x = [p%v0, p%kappa, p%theta, p%sigma, p%rho]
    end function heston_vector

    pure function four_two_vector(p) result(x)
        type(four_two_parameters), intent(in) :: p
        real(dp) :: x(7)

        x = [p%v0, p%kappa, p%theta, p%sigma, p%rho, p%a, p%b]
    end function four_two_vector

    pure function svvj_vector(p) result(x)
        type(svvj_parameters), intent(in) :: p
        real(dp) :: x(7)

        x = [p%v0, p%kappa, p%theta, p%sigma, p%rho, p%lambda, p%eta]
    end function svvj_vector

    pure function svcj_vector(p) result(x)
        type(svvj_parameters), intent(in) :: p
        real(dp) :: x(10)

        x = [p%v0, p%kappa, p%theta, p%sigma, p%rho, p%lambda, p%eta, p%mu_j, p%rho_j, p%delta_j]
    end function svcj_vector

    pure function bergomi2f_vector(p) result(x)
        type(bergomi2f_parameters), intent(in) :: p
        real(dp) :: x(10)

        x = [p%nu, p%theta, p%k1, p%k2, p%rho12, p%rho_s1, p%rho_s2, p%xi0, p%xi_inf, p%xi_kappa]
    end function bergomi2f_vector

    pure type(bergomi2f_parameters) function bergomi2f_model(x)
        real(dp), intent(in) :: x(:)

        bergomi2f_model = bergomi2f_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10))
    end function bergomi2f_model

    ! beta0 beta1 beta2 lambda10 lambda11 theta1 lambda20 lambda21 theta2 r10 r20.
    pure function pdv_vector(p) result(x)
        type(pdv_parameters), intent(in) :: p
        real(dp) :: x(11)

        x = [p%beta0, p%beta1, p%beta2, p%lambda10, p%lambda11, p%theta1, p%lambda20, p%lambda21, p%theta2, &
            p%r10, p%r20]
    end function pdv_vector

    ! 13 values: pdv_vector (flat state), sigma_min, sigma_max; 15: the nine,
    ! R1,0 R1,1 R2,0 R2,1, sigma_min, sigma_max.
    pure type(pdv_parameters) function pdv_model(x) result(m)
        real(dp), intent(in) :: x(:)

        if (size(x) == 13) then
            m = pdv_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(10), x(11), x(11), &
                x(12), x(13))
        else
            m = pdv_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(11), x(12), x(13), &
                x(14), x(15))
        end if
    end function pdv_model

    pure function dmr_vector(p) result(x)
        type(dmr_parameters), intent(in) :: p
        real(dp) :: x(12)

        x = [p%v0, p%vp0, p%kappa1, p%kappa2, p%theta, p%eta1, p%eta2, p%alpha, p%beta, p%rho1, p%rho2, p%rho12]
    end function dmr_vector

    pure type(dmr_parameters) function dmr_model(x)
        real(dp), intent(in) :: x(:)

        dmr_model = dmr_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(11), x(12))
    end function dmr_model

    pure function ck_vector(p) result(x)
        type(ck_parameters), intent(in) :: p
        real(dp) :: x(11)

        x = [p%xi0, p%xi_inf, p%xi_kappa, p%sigma_z, p%k, p%lambda_j, p%eta_j, p%rho, p%lambda_s, p%mu_s, p%delta_s]
    end function ck_vector

    pure type(ck_parameters) function ck_model(x)
        real(dp), intent(in) :: x(:)

        ck_model = ck_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), x(9), x(10), x(11))
    end function ck_model

    ! [free values, mask(11), values(11), reference intensity] to the eleven
    ! parameters, as dmr_full.
    pure function ck_full(theta) result(x)
        real(dp), intent(in) :: theta(:)
        real(dp) :: x(11)
        integer :: nf, i, j

        nf = size(theta) - 23
        j = 0
        do i = 1, 11
            if (theta(nf + i) > 0.5_dp .or. j >= nf) then
                x(i) = theta(nf + 11 + i)
            else
                j = j + 1
                x(i) = theta(j)
            end if
        end do
    end function ck_full

    ! [free values, mask(12), values(12)] to the twelve parameters: where
    ! mask is 1 the value is held, elsewhere the next free value is used.
    ! The eight GARCH values from the free ones, the mask and the full values.
    pure function garch_full(theta) result(x)
        real(dp), intent(in) :: theta(:)
        real(dp) :: x(garch_q_np)
        integer :: nf, i, j

        nf = size(theta) - 2*garch_q_np
        j = 0
        do i = 1, garch_q_np
            if (theta(nf + i) > 0.5_dp .or. j >= nf) then
                x(i) = theta(nf + garch_q_np + i)
            else
                j = j + 1
                x(i) = theta(j)
            end if
        end do
    end function garch_full

    pure function dmr_full(theta) result(x)
        real(dp), intent(in) :: theta(:)
        real(dp) :: x(12)
        integer :: nf, i, j

        nf = size(theta) - 24
        j = 0
        do i = 1, 12
            if (theta(nf + i) > 0.5_dp .or. j >= nf) then
                x(i) = theta(nf + 12 + i)
            else
                j = j + 1
                x(i) = theta(j)
            end if
        end do
    end function dmr_full

    ! rho H nu lambda theta v0, then the number of factors.
    pure function lrh_vector(p) result(x)
        type(lrh_parameters), intent(in) :: p
        real(dp) :: x(7)

        x = [p%rho, p%h, p%nu, p%lambda, p%theta, p%v0, real(p%factors, dp)]
    end function lrh_vector

    pure type(lrh_parameters) function lrh_model(x)
        real(dp), intent(in) :: x(:)

        lrh_model = lrh_parameters(x(1), x(2), x(3), x(4), x(5), x(6), nint(x(7)))
    end function lrh_model

    ! rho H eta xi0 xi_inf xi_kappa, then the number of factors.
    pure function rbergomi_vector(p) result(x)
        type(rbergomi_parameters), intent(in) :: p
        real(dp) :: x(7)

        x = [p%rho, p%h, p%eta, p%xi0, p%xi_inf, p%xi_kappa, real(p%factors, dp)]
    end function rbergomi_vector

    pure type(rbergomi_parameters) function rbergomi_model(x)
        real(dp), intent(in) :: x(:)

        rbergomi_model = rbergomi_parameters(x(1), x(2), x(3), x(4), x(5), x(6), nint(x(7)))
    end function rbergomi_model

    ! rho alpha lambda theta a b c z0, then the number of factors.
    pure function qrh_vector(p) result(x)
        type(qrh_parameters), intent(in) :: p
        real(dp) :: x(9)

        x = [p%rho, p%alpha, p%lambda, p%theta, p%a, p%b, p%c, p%z0, real(p%factors, dp)]
    end function qrh_vector

    pure type(qrh_parameters) function qrh_model(x)
        real(dp), intent(in) :: x(:)

        qrh_model = qrh_parameters(x(1), x(2), x(3), x(4), x(5), x(6), x(7), x(8), nint(x(9)))
    end function qrh_model

    pure function quintic_vector(p) result(x)
        type(quintic_parameters), intent(in) :: p
        real(dp) :: x(9)

        x = [p%rho, p%h, p%eps, p%a0, p%a3, p%a5, p%xi0, p%xi_inf, p%xi_kappa]
    end function quintic_vector

    pure type(quintic_parameters) function quintic_model(x)
        real(dp), intent(in) :: x(:)

        quintic_model = quintic_parameters(x(1), x(2), x(3), x(4), 1.0_dp, x(5), x(6), x(7), x(8), x(9))
    end function quintic_model

    pure function sz_vector(p) result(x)
        type(sz_parameters), intent(in) :: p
        real(dp) :: x(5)

        x = [p%sigma0, p%kappa, p%theta, p%nu, p%rho]
    end function sz_vector

    pure function three_halves_vector(p) result(x)
        type(three_halves_parameters), intent(in) :: p
        real(dp) :: x(5)

        x = [p%v0, p%kappa, p%theta, p%epsilon, p%rho]
    end function three_halves_vector
end module qf_vix_joint
