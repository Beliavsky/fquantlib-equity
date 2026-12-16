! Fits the Guyon-Lekeufack path-dependent volatility model to a daily history.
!   pdv_history_fit [prices.csv] [series_out.csv | -] [price_column]
! prices.csv (default spy_vix.csv): a header row, then one row per date. The
! first column is the date; the column named price_column (default SPY; GSPC
! for the S&P 500 index, any case) holds the closes; columns named VIX1D, VIX9D, VIX, VIX3M, VIX6M (an optional leading ^,
! any case) are implied-volatility indices with tenors of 1, 9, 30, 93 and 183
! calendar days. Other columns (VVIX) are ignored. Blank fields are missing.
! Returns are log changes between consecutive closes, one trading day (dt =
! 1/252) each; the first 500 returns only warm up the state.
! Fits, each printed with its Gaussian log-likelihood of the returns:
!   gjr          GJR-GARCH(1,1) by maximum likelihood (benchmark)
!   nagarch      NAGARCH(1,1) by maximum likelihood (benchmark)
!   pdv_returns  PDV by quasi-maximum likelihood of the returns (P)
!   pdv_direct   PDV, VIX = 100 sigma_{t+1} (the paper's regression)
!   pdv_model    PDV, every index = model expected volatility over its tenor
!                (Monte Carlo from each day's state), started from pdv_direct
! The last two need a VIX column. series_out.csv gets one row per return:
! date, return, sigma of each PDV fit, then market and pdv_model values of
! each index.
program pdv_history_fit
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_pdv, only: pdv_parameters
    use qf_pdv_history, only: pdv_history_fit_result, pdv_fit_returns, pdv_fit_vix, pdv_vix_series, pdv_filter, &
        pdv_tenor_steps, pdv_vix_direct, pdv_vix_model
    use qf_garch_fit, only: gjr_garch_fit_result, gjr_garch_fit, nagarch_fit_result, nagarch_fit
    implicit none
    real(dp), parameter :: dt = 1.0_dp/252
    integer, parameter :: warmup = 500
    character(len=8), parameter :: names(5) = [character(len=8) :: 'VIX1D', 'VIX9D', 'VIX', 'VIX3M', 'VIX6M']
    real(dp), parameter :: tenor_days(5) = [1.0_dp, 9.0_dp, 30.0_dp, 93.0_dp, 183.0_dp]
    real(dp), parameter :: tenor_weight(5) = [0.25_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp]
    character(len=512) :: path, out_path
    character(len=32) :: price_name
    character(len=32), allocatable :: dates(:)
    real(dp), allocatable :: price(:), table(:,:), returns(:), vix(:,:), days(:), weights(:), mv(:,:)
    integer, allocatable :: tenor_col(:)
    character(len=8), allocatable :: tenor_name(:)
    type(pdv_parameters) :: start
    type(pdv_history_fit_result) :: fr, fd, fm
    type(gjr_garch_fit_result) :: g
    type(nagarch_fit_result) :: na
    integer :: n, i, k, ivix, ntenor
    logical :: have_vix

    path = 'spy_vix.csv'
    out_path = ''
    if (command_argument_count() >= 1) call get_command_argument(1, path)
    if (command_argument_count() >= 2) call get_command_argument(2, out_path)
    if (out_path == '-') out_path = ''
    price_name = 'SPY'
    if (command_argument_count() >= 3) call get_command_argument(3, price_name)
    price_name = upper(adjustl(price_name))
    call read_table(trim(path))
    n = size(returns)
    if (n <= warmup + 250) error stop 'need more than 750 returns'
    ntenor = size(tenor_col)
    have_vix = any(tenor_name == 'VIX')
    write(output_unit, '(a,a,a,i0,a,a,a,a)') 'returns of ', trim(price_name), ': ', n, ' (', trim(dates(1)), ' to ', trim(dates(n))//')'
    write(output_unit, '(a,i0,a,a)') 'warm-up returns: ', warmup, ', fitted from ', trim(dates(warmup + 1))
    do k = 1, ntenor
        write(output_unit, '(a,a,a,i0,a)') 'index ', trim(tenor_name(k)), ': ', &
            count(ieee_is_finite(vix(warmup+1:, k))), ' fitted observations'
    end do

    g = gjr_garch_fit(returns(warmup+1:))
    na = nagarch_fit(returns(warmup+1:))
    start = pdv_parameters(0.04_dp, -0.06_dp, 0.7_dp, 40.0_dp, 6.0_dp, 0.3_dp, 25.0_dp, 2.5_dp, 0.5_dp, 0.0_dp, &
        0.0_dp, sum(returns(:warmup)**2)/warmup/dt, sum(returns(:warmup)**2)/warmup/dt)
    fr = pdv_fit_returns(returns, dt, start, warmup)
    if (have_vix) then
        ivix = findloc(tenor_name, 'VIX', dim=1)
        fd = pdv_fit_vix(returns, dt, [30.0_dp], vix(:, ivix:ivix), [1.0_dp], start, warmup, pdv_vix_direct)
        fm = pdv_fit_vix(returns, dt, days, vix, weights, with_state(fd%model, start), warmup, pdv_vix_model)
    end if

    write(output_unit, '(/,a)') 'aic = 2 k - 2 loglik (k = 4 for the GARCH models, 9 for PDV): lower is better'
    write(output_unit, '(a)') 'fit,status,iterations,loglik,aic,beta0,beta1,beta2,lambda10,lambda11,theta1,' // &
        'lambda20,lambda21,theta2'
    write(output_unit, '(a,",",i0,",",i0,2(",",f14.3),",omega=",es11.4,",alpha=",f8.5,",gamma=",f8.5,",beta=",f8.5)') &
        'gjr', g%status, g%iterations, g%loglik, 8 - 2*g%loglik, g%omega, g%alpha, g%gamma, g%beta
    write(output_unit, '(a,",",i0,",",i0,2(",",f14.3),",omega=",es11.4,",alpha=",f8.5,",beta=",f8.5,",theta=",f8.5)') &
        'nagarch', na%status, na%iterations, na%loglik, 8 - 2*na%loglik, na%omega, na%alpha, na%beta, na%theta
    call fit_row('pdv_returns', fr)
    if (have_vix) then
        call fit_row('pdv_direct', fd)
        call fit_row('pdv_model', fm)
        write(output_unit, '(/,a)') 'RMSE of log(model/market) per index:'
        write(output_unit, '(a,f8.4)') '  pdv_direct VIX: ', fd%rmse(1)
        do k = 1, ntenor
            write(output_unit, '(a,a,a,f8.4,a,i0,a)') '  pdv_model ', trim(tenor_name(k)), ': ', fm%rmse(k), ' (', &
                fm%count(k), ' days)'
        end do
        call today()
    end if
    if (len_trim(out_path) > 0) call write_series()
contains
    pure type(pdv_parameters) function with_state(m, s)
        type(pdv_parameters), intent(in) :: m, s

        with_state = m
        with_state%r10 = s%r10
        with_state%r11 = s%r11
        with_state%r20 = s%r20
        with_state%r21 = s%r21
    end function with_state

    subroutine fit_row(name, f)
        character(*), intent(in) :: name
        type(pdv_history_fit_result), intent(in) :: f

        write(output_unit, '(a,",",i0,",",i0,2(",",f14.3),9(",",f10.5))') name, f%status, f%iterations, f%loglik, &
            18 - 2*f%loglik, f%model%beta0, f%model%beta1, f%model%beta2, f%model%lambda10, f%model%lambda11, &
            f%model%theta1, f%model%lambda20, f%model%lambda21, f%model%theta2
    end subroutine fit_row

    ! The last day: market indices against pdv_model's term structure, and
    ! the state to hand to the option fit (fit_pdv_spx_vix with state).
    subroutine today()
        real(dp) :: v(n, 5), r1, r2
        logical :: need(n, 5)
        integer :: j

        r1 = (1 - fm%model%theta1)*fm%model%r10 + fm%model%theta1*fm%model%r11
        r2 = (1 - fm%model%theta2)*fm%model%r20 + fm%model%theta2*fm%model%r21
        write(output_unit, '(/,a,a)') 'last day ', trim(dates(n))
        write(output_unit, '(a,4es13.5)') '  pdv_model state R1,0 R1,1 R2,0 R2,1:', fm%model%r10, fm%model%r11, &
            fm%model%r20, fm%model%r21
        write(output_unit, '(a,f8.3)') '  pdv_model 100 sigma for the next day:', 100*min(fm%model%sigma_max, &
            max(fm%model%sigma_min, fm%model%beta0 + fm%model%beta1*r1 + fm%model%beta2*sqrt(max(r2, 0.0_dp))))
        need = .false.
        need(n, :) = .true.
        call pdv_vix_series(start_of(fm%model), returns, dt, pdv_tenor_steps(tenor_days), pdv_vix_model, v, need, &
            pairs=4096)
        write(output_unit, '(a)') '  tenor_days,market,pdv_model'
        do j = 1, 5
            write(output_unit, '(f6.0,",",a,",",f8.3)') tenor_days(j), trim(market_value(j)), v(n, j)
        end do
    end subroutine today

    function market_value(j) result(s)
        integer, intent(in) :: j
        character(len=16) :: s
        integer :: k

        s = ''
        do k = 1, ntenor
            if (tenor_name(k) == names(j) .and. ieee_is_finite(vix(n, k))) write(s, '(f8.3)') vix(n, k)
        end do
    end function market_value

    subroutine write_series()
        real(dp) :: sr(n), sd(n), sm(n), st(4, n + 1)
        integer :: u, t

        call pdv_filter(start_of(fr%model), returns, dt, sr, st)
        sd = ieee_value(0.0_dp, ieee_quiet_nan)
        sm = sd
        allocate(mv(n, ntenor))
        mv = ieee_value(0.0_dp, ieee_quiet_nan)
        if (have_vix) then
            call pdv_filter(start_of(fd%model), returns, dt, sd, st)
            call pdv_filter(start_of(fm%model), returns, dt, sm, st)
            call pdv_vix_series(start_of(fm%model), returns, dt, pdv_tenor_steps(days), pdv_vix_model, mv)
        end if
        open(newunit=u, file=trim(out_path), status='replace', action='write')
        write(u, '(a)', advance='no') 'date,return,sigma_pdv_returns,sigma_pdv_direct,sigma_pdv_model'
        do k = 1, ntenor
            write(u, '(a)', advance='no') ','//trim(tenor_name(k))//','//trim(tenor_name(k))//'_pdv_model'
        end do
        write(u, '(a)') ''
        do t = 1, n
            write(u, '(a,4(",",es14.6))', advance='no') trim(dates(t)), returns(t), sr(t), sd(t), sm(t)
            do k = 1, ntenor
                write(u, '(2(",",es14.6))', advance='no') vix(t, k), mv(t, k)
            end do
            write(u, '(a)') ''
        end do
        close(u)
        write(output_unit, '(/,a,a)') 'series written to ', trim(out_path)
    end subroutine write_series

    ! Fitted models carry the state after the last return; the series need
    ! the state at day 1 (start's).
    pure type(pdv_parameters) function start_of(m)
        type(pdv_parameters), intent(in) :: m

        start_of = with_state(m, start)
    end function start_of

    subroutine read_table(file)
        character(*), intent(in) :: file
        character(len=4096) :: line
        character(len=64), allocatable :: head(:), fld(:)
        integer :: u, io, nrow, ncol, r, c, iprice, m
        real(dp), allocatable :: px(:)
        logical, allocatable :: keep(:)

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the prices file'
        read(u, '(a)', iostat=io) line
        if (io /= 0) error stop 'empty prices file'
        call split(line, head)
        ncol = size(head)
        iprice = 0
        allocate(tenor_col(0), tenor_name(0))
        do c = 2, ncol
            head(c) = upper(adjustl(head(c)))
            if (head(c)(1:1) == '^') head(c) = head(c)(2:)
            if (head(c) == price_name) iprice = c
            do k = 1, 5
                if (head(c) == names(k)) then
                    tenor_col = [tenor_col, c]
                    tenor_name = [tenor_name, names(k)]
                end if
            end do
        end do
        if (iprice == 0) error stop 'no column with the price name'
        nrow = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            if (len_trim(line) > 0) nrow = nrow + 1
        end do
        rewind(u)
        read(u, '(a)') line
        allocate(dates(nrow), table(nrow, ncol))
        table = ieee_value(0.0_dp, ieee_quiet_nan)
        r = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            if (len_trim(line) == 0) cycle
            r = r + 1
            call split(line, fld)
            dates(r) = fld(1)
            do c = 2, min(ncol, size(fld))
                if (len_trim(fld(c)) == 0) cycle
                read(fld(c), *, iostat=io) table(r, c)
                if (io /= 0) table(r, c) = ieee_value(0.0_dp, ieee_quiet_nan)
            end do
        end do
        close(u)
        ! Rows with a positive close; a return spans consecutive such rows.
        keep = ieee_is_finite(table(:, iprice))
        where (keep) keep = table(:, iprice) > 0
        px = pack(table(:, iprice), keep)
        m = size(px)
        if (m < 2) error stop 'fewer than two closes'
        returns = log(px(2:)/px(:m-1))
        dates = pack(dates, keep)
        dates = dates(2:)
        allocate(vix(m - 1, size(tenor_col)), days(size(tenor_col)), weights(size(tenor_col)))
        ! The index on the date of each return: return t ends at kept row t + 1.
        do k = 1, size(tenor_col)
            px = pack(table(:, tenor_col(k)), keep)
            vix(:, k) = px(2:)
            days(k) = tenor_days(findloc(names, tenor_name(k), dim=1))
            weights(k) = tenor_weight(findloc(names, tenor_name(k), dim=1))
        end do
    end subroutine read_table

    subroutine split(line, f)
        character(*), intent(in) :: line
        character(len=64), allocatable, intent(out) :: f(:)
        integer :: i0, j

        allocate(f(0))
        i0 = 1
        do j = 1, len_trim(line)
            if (line(j:j) == ',') then
                f = [f, line(i0:j-1)]
                i0 = j + 1
            end if
        end do
        f = [f, line(i0:len_trim(line))]
    end subroutine split

    pure function upper(s) result(u)
        character(*), intent(in) :: s
        character(len=len(s)) :: u
        integer :: j

        u = s
        do j = 1, len(s)
            if (s(j:j) >= 'a' .and. s(j:j) <= 'z') u(j:j) = achar(iachar(s(j:j)) - 32)
        end do
    end function upper
end program pdv_history_fit
