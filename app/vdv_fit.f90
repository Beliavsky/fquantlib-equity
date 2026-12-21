! Calibrate the LV-VIX version of the VIX-derived volatility (VDV) model of
! Zaugg and Grzelak (arXiv 2608.01479) to VIX futures, VIX options and SPX
! options, for each mean-reversion speed k on a list:
!   1. theta_t from the VIX futures, sigma_LV expiry by expiry from VIX options;
!   2. the coupling function psi on [0, T_F + Theta], T_F the last SPX expiry;
!   3. Monte Carlo of X, and rho fitted to SPX options.
!
!   vdv_fit [detail] < input
!
! Input (free format; VIX in index points, as quoted):
!   vix_spot x0
!   k k1 k2 ...
!   paths n
!   seed s
!   substeps n                        (optional, default 2: Monte Carlo steps
!                                      per day)
!   vix_slices n
!   maturity rate future nquotes      (n times; then side strike price rows,
!                                      side 1 call, -1 put)
!   spx_slices n
!   spot maturity rate dividend_yield nquotes   (n times; then rows)
! Output per k: the VIX option fit (implied-vol RMSE in vol points by
! expiry), the paper's terminal polynomial (decimal units), the initial SPX
! variance psi_0(x0) as a volatility, the share of negative psi values on the
! fit range, the consistency error at t = 0, rho, the SPX implied-vol and
! price RMSE, and Monte Carlo checks of the VIX futures and options. With
! detail, option-by-option vols for the best k.
program vdv_fit
    use, intrinsic :: iso_fortran_env, only: input_unit, output_unit, int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use qf_equity, only: dp, qf_call, qf_put, iv_result, bsm_implied_vol
    use qf_vdv
    implicit none
    type(vdv_vix_slice), allocatable :: vs(:)
    type(vdv_spx_slice), allocatable :: ss(:)
    type(vdv_process) :: p
    type(vdv_model) :: m
    real(dp), allocatable :: ks(:), spot(:), av(:, :), bm(:, :), xv(:, :), rmse(:), tspx(:), tvix(:)
    real(dp), allocatable :: best_av(:, :), best_bm(:, :), best_xv(:, :)
    character(len=1024) :: line
    character(len=32) :: word
    integer :: io, i, j, n, nk, npath, ik, ibest, nsub
    integer(int64) :: seed
    real(dp) :: x0, tf, q(2), rho, vr, pr, cons, v0, fr, orr, best, best_rho, mc, pm(1)
    logical :: detail
    type(iv_result) :: iv1, iv2

    detail = .false.
    if (command_argument_count() >= 1) then
        call get_command_argument(1, word)
        detail = trim(word) == 'detail'
    end if
    read(input_unit, *, iostat=io) word, x0
    if (io /= 0 .or. word /= 'vix_spot') error stop 'expected: vix_spot x0'
    x0 = x0/100
    read(input_unit, '(a)', iostat=io) line
    read(line, *, iostat=io) word
    if (word /= 'k') error stop 'expected: k k1 k2 ...'
    do nk = 1, 64
        if (allocated(ks)) deallocate(ks)
        allocate(ks(nk))
        read(line, *, iostat=io) word, ks
        if (io /= 0) exit
    end do
    nk = nk - 1
    if (nk < 1) error stop 'k: give at least one value'
    deallocate(ks)
    allocate(ks(nk))
    read(line, *) word, ks
    read(input_unit, *, iostat=io) word, npath
    if (io /= 0 .or. word /= 'paths') error stop 'expected: paths n'
    npath = 2*max(1, npath/2)
    read(input_unit, *, iostat=io) word, seed
    if (io /= 0 .or. word /= 'seed') error stop 'expected: seed s'
    nsub = 2
    read(input_unit, '(a)', iostat=io) line
    read(line, *, iostat=io) word
    if (word == 'substeps') then
        read(line, *, iostat=io) word, nsub
        if (io /= 0 .or. nsub < 1) error stop 'expected: substeps n'
    else
        backspace(input_unit)
    end if
    read(input_unit, *, iostat=io) word, n
    if (io /= 0 .or. word /= 'vix_slices') error stop 'expected: vix_slices n'
    allocate(vs(n))
    do i = 1, n
        read(input_unit, *, iostat=io) vs(i)%maturity, vs(i)%rate, vs(i)%future, j
        if (io /= 0) error stop 'expected: maturity rate future nquotes'
        vs(i)%future = vs(i)%future/100
        allocate(vs(i)%side(j), vs(i)%strike(j), vs(i)%price(j))
        do j = 1, size(vs(i)%side)
            read(input_unit, *, iostat=io) vs(i)%side(j), vs(i)%strike(j), vs(i)%price(j)
            if (io /= 0) error stop 'expected: side strike price'
        end do
        vs(i)%strike = vs(i)%strike/100
        vs(i)%price = vs(i)%price/100
    end do
    read(input_unit, *, iostat=io) word, n
    if (io /= 0 .or. word /= 'spx_slices') error stop 'expected: spx_slices n'
    allocate(ss(n), spot(n))
    do i = 1, n
        read(input_unit, *, iostat=io) spot(i), ss(i)%maturity, ss(i)%rate, ss(i)%div, j
        if (io /= 0) error stop 'expected: spot maturity rate dividend_yield nquotes'
        allocate(ss(i)%side(j), ss(i)%strike(j), ss(i)%price(j))
        do j = 1, size(ss(i)%side)
            read(input_unit, *, iostat=io) ss(i)%side(j), ss(i)%strike(j), ss(i)%price(j)
            if (io /= 0) error stop 'expected: side strike price'
        end do
    end do
    tspx = ss%maturity
    tvix = vs%maturity
    tf = maxval(tspx)
    write(output_unit, '(a,f0.2,a,i0,a,i0,a,i0,a,i0,a)') 'VIX ', 100*x0, '; ', size(vs), ' VIX expiries, ', &
        size(ss), ' SPX expiries; ', npath, ' paths, ', nsub, ' steps a day'
    if (tf + vdv_window_30d > maxval(tvix) + 1.0e-9_dp) write(output_unit, '(a)') &
        'note: T_F + 30 days is past the last VIX expiry; sigma_LV is extended flat in time'
    write(output_unit, '(a)') 'k,vix_vol_rmse_by_expiry,a0,a1,a2,spx_vol0,negative_psi_share,consistency_t0,'// &
        'rho,spx_vol_rmse_points,spx_price_rmse,mc_future_rmse_points,mc_vix_vol_rmse_points'
    allocate(rmse(size(vs)), av(npath, size(ss)), bm(npath, size(ss)), xv(npath, size(vs)))
    best = huge(1.0_dp)
    ibest = 0
    do ik = 1, nk
        call vdv_set_lv_nodes(p, ks(ik), x0, vs, 6)
        call vdv_calibrate_lv(p, vs, rmse)
        call vdv_quantiles(p, tf, [0.005_dp, 0.995_dp], q)
        call vdv_build(m, p, tf, 30, q(1), q(2), 401, log(0.02_dp), log(4.0_dp), 4)
        cons = vdv_consistency(m, 0.0_dp, 0.99_dp*x0, 1.01_dp*x0, 4)
        v0 = vdv_psi(m, 0.0_dp, x0)
        call vdv_simulate(m, npath, seed, m%h/nsub, tspx, av, bm, tvix, xv)
        call vdv_fit_rho(av, bm, spot(1), ss, rho, vr, pr)
        call vix_mc_errors(fr, orr)
        write(output_unit, '(f0.3,",",a,3(",",es12.5),",",f0.4,",",f0.4,",",es9.2,",",f0.4,",",f0.3,",",f0.3,'// &
            '",",f0.3,",",f0.3)') ks(ik), rmse_text(), m%a, sqrt(v0), &
            real(m%negative, dp)/max(1, count(exp(m%y) >= q(1) .and. exp(m%y) <= q(2))*(m%n + 1)), cons, rho, &
            100*vr, pr, 100*fr, 100*orr
        if (vr < best) then
            best = vr
            ibest = ik
            best_rho = rho
            best_av = av
            best_bm = bm
            best_xv = xv
        end if
    end do
    write(output_unit, '(a,f0.3,a,f0.3,a,f0.3,a)') 'best k ', ks(ibest), ' (rho ', best_rho, ', SPX vol RMSE ', &
        100*best, ' points)'
    if (.not. detail) stop
    write(output_unit, '(/,a)') 'spx: maturity,side,strike,quote,quote_vol,model,model_vol'
    do i = 1, size(ss)
        pr = 0
        block
            real(dp) :: prices(size(ss(i)%strike))
            prices = vdv_spx_prices(best_av(:, i), best_bm(:, i), best_rho, spot(1), ss(i))
            do j = 1, size(ss(i)%strike)
                iv1 = bsm_implied_vol(ss(i)%side(j), spot(1), ss(i)%strike(j), ss(i)%maturity, ss(i)%rate, ss(i)%div, &
                    ss(i)%price(j))
                iv2 = bsm_implied_vol(ss(i)%side(j), spot(1), ss(i)%strike(j), ss(i)%maturity, ss(i)%rate, ss(i)%div, &
                    prices(j))
                write(output_unit, '(f0.5,",",i0,",",f0.2,",",f0.3,",",f0.4,",",f0.3,",",f0.4)') ss(i)%maturity, &
                    ss(i)%side(j), ss(i)%strike(j), ss(i)%price(j), iv1%vol, prices(j), iv2%vol
            end do
        end block
    end do
    write(output_unit, '(/,a)') 'vix (Monte Carlo of the best k): maturity,side,strike,quote,quote_vol,model,model_vol'
    do i = 1, size(vs)
        do j = 1, size(vs(i)%strike)
            mc = exp(-vs(i)%rate*vs(i)%maturity)*sum(max(vs(i)%side(j)*(best_xv(:, i) - vs(i)%strike(j)), 0.0_dp)) &
                /npath
            iv1 = bsm_implied_vol(vs(i)%side(j), vs(i)%future, vs(i)%strike(j), vs(i)%maturity, vs(i)%rate, &
                vs(i)%rate, vs(i)%price(j))
            iv2 = bsm_implied_vol(vs(i)%side(j), vs(i)%future, vs(i)%strike(j), vs(i)%maturity, vs(i)%rate, &
                vs(i)%rate, mc)
            write(output_unit, '(f0.5,",",i0,",",f0.2,",",f0.3,",",f0.4,",",f0.3,",",f0.4)') vs(i)%maturity, &
                vs(i)%side(j), 100*vs(i)%strike(j), 100*vs(i)%price(j), iv1%vol, 100*mc, iv2%vol
        end do
    end do
    pm = 0
contains
    function rmse_text() result(s)
        character(len=:), allocatable :: s
        character(len=16) :: w
        integer :: l

        s = ''
        do l = 1, size(rmse)
            write(w, '(f0.3)') 100*rmse(l)
            s = s//trim(w)
            if (l < size(rmse)) s = s//' '
        end do
    end function rmse_text

    ! RMSE of Monte Carlo VIX futures (decimal) and of Monte Carlo VIX option
    ! implied vols against the quotes
    subroutine vix_mc_errors(fut, opt)
        real(dp), intent(out) :: fut, opt
        real(dp) :: e, c, price
        integer :: a, b, cnt
        type(iv_result) :: ia, ib

        fut = 0
        e = 0
        cnt = 0
        do a = 1, size(vs)
            fut = fut + (sum(xv(:, a))/npath - vs(a)%future)**2
            do b = 1, size(vs(a)%strike)
                price = exp(-vs(a)%rate*vs(a)%maturity)*sum(max(vs(a)%side(b)*(xv(:, a) - vs(a)%strike(b)), 0.0_dp)) &
                    /npath
                ia = bsm_implied_vol(vs(a)%side(b), vs(a)%future, vs(a)%strike(b), vs(a)%maturity, vs(a)%rate, &
                    vs(a)%rate, vs(a)%price(b))
                ib = bsm_implied_vol(vs(a)%side(b), vs(a)%future, vs(a)%strike(b), vs(a)%maturity, vs(a)%rate, &
                    vs(a)%rate, price)
                if (ia%status == 0 .and. ib%status == 0 .and. ieee_is_finite(ia%vol) .and. ieee_is_finite(ib%vol)) then
                    c = ib%vol - ia%vol
                    e = e + c*c
                    cnt = cnt + 1
                end if
            end do
        end do
        fut = sqrt(fut/size(vs))
        opt = sqrt(e/max(cnt, 1))
    end subroutine vix_mc_errors
end program vdv_fit
