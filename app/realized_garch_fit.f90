! Does realized variance from intraday data improve a daily GARCH for SPY?
!
!   realized_garch_fit indices.csv rv.csv
!
! indices.csv: Date, SPY (dividend-adjusted close) and VIX columns
! (spy_vxx_vix.csv); rv.csv: date, rv5, rk, ... from tools/spy_realized.py.
! Sample: the days in rv.csv, with R_t the close-to-close SPY log return into
! day t. All models have normal shocks, so their return log-likelihoods l_R
! are comparable:
!   NAGARCH                 h_t+1 = omega + alpha h_t (z_t - theta)^2 + beta h_t
!   NAGARCH + VIX           the same, with variance h_t exp(2 g log(VIX_t-1/20))
!   EGARCH-type             Realized GARCH with gamma = 0 (returns only)
!   Realized GARCH, x = rk  realized kernel (open to close)
!   Realized GARCH, x = rv5 5-minute realized variance (open to close)
!   Realized GARCH, x = VIX (VIX_t/100)^2/252 as the measure
! Reported: l_R, l_x, the persistence, Vuong statistics on l_R against
! NAGARCH + VIX (> 0: the row's model is better), and how well each model's
! variance for day t (known the day before) tracks that day's realized kernel.
program realized_garch_fit
    use iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_vx_garch
    use qf_realized_garch
    implicit none
    character(len=1024) :: arg1, arg2
    character(len=10), allocatable :: idate(:), rdate(:)
    real(dp), allocatable :: ispy(:), ivix(:), rv5(:), rk(:), r(:), vixp(:), vixd(:)
    real(dp), allocatable :: ll(:, :), lh(:, :)
    integer :: n, nm
    integer, parameter :: nmod = 6
    character(len=24), parameter :: mname(nmod) = [character(len=24) :: 'NAGARCH', 'NAGARCH + VIX', &
        'EGARCH-type (gamma = 0)', 'Realized GARCH, rk', 'Realized GARCH, rv5', 'Realized GARCH, VIX']
    type(rg_result) :: rres(nmod)
    type(vx_garch_result) :: vres(2)
    real(dp) :: lr_tot(nmod), lx_tot(nmod), pers(nmod)
    integer :: npar(nmod), k

    if (command_argument_count() < 2) error stop 'usage: realized_garch_fit indices.csv rv.csv'
    call get_command_argument(1, arg1)
    call get_command_argument(2, arg2)
    call read_indices(trim(arg1))
    call read_rv(trim(arg2))
    call align()
    allocate(ll(n, nmod), lh(n, nmod))
    write(output_unit, '(a,a,a,a,a,i0,a)') 'SPY ', rdate(1), ' to ', rdate(n), ': ', n, ' daily returns'
    write(output_unit, '(a,f0.4,a,f0.4,a,f0.4)') 'annualized vol: close to close ', sqrt(252*sum(r**2)/n), &
        '; realized kernel ', sqrt(252*sum(rk)/n), '; VIX mean ', sum(vixd)/n/100

    do k = 1, 2
        call fit_nagarch(k - 1, vres(k), ll(:, k), lh(:, k))
        lr_tot(k) = vres(k)%loglik
        lx_tot(k) = 0
        pers(k) = vx_garch_persistence(vres(k)%p)
        npar(k) = count(vres(k)%free)
    end do
    call fit_rg(3, rk, .false.)
    call fit_rg(4, rk, .true.)
    call fit_rg(5, rv5, .true.)
    call fit_rg(6, (vixd/100)**2/252, .true.)

    write(output_unit, '(/,a)') 'model,l_R,l_x,return parameters,persistence,Vuong l_R vs NAGARCH + VIX,' // &
        'corr(log h_t, log rk_t),mean log(rk_t/h_t)'
    do k = 1, nmod
        write(output_unit, '(a,",",f0.1,",",f0.1,",",i0,",",f0.4,",",f0.2,",",f0.3,",",f0.3)') trim(mname(k)), &
            lr_tot(k), lx_tot(k), npar(k), pers(k), vuong(ll(:, k) - ll(:, 2)), corr(lh(:, k), log(rk)), &
            sum(log(rk) - lh(:, k))/n
    end do

    call show_nagarch(vres(1), 'NAGARCH')
    call show_nagarch(vres(2), 'NAGARCH + VIX')
    do k = 3, nmod
        call show_rg(rres(k), mname(k))
    end do
contains
    subroutine fit_nagarch(ncov, res, lday, logh)
        integer, intent(in) :: ncov
        type(vx_garch_result), intent(out) :: res
        real(dp), intent(out) :: lday(:), logh(:)
        type(vx_garch_data) :: d
        type(vx_garch_params) :: p
        logical :: free(vxg_np)
        real(dp) :: xx(vxg_ncov, n), h(n), z(n)
        integer :: one(n), dnum(n), j
        real(dp) :: tau(n)

        xx = 0
        if (ncov > 0) xx(1, :) = log(vixp/20)
        one = 1
        tau = 30
        dnum = [(j, j = 1, n)]
        call vx_garch_set_data(dnum, one, tau, r, 0.0_dp, 1000.0_dp, d, x=xx)
        p%kind = vxg_nagarch
        p%nu = 0
        p%k1 = 1
        p%k2 = 10
        p%b = 1
        p%rho = 1
        p%alpha = 0.1_dp
        p%theta = 1
        p%beta = 0.95_dp - p%alpha*(1 + p%theta**2)
        p%omega = sum(r**2)/n*(1 - vx_garch_persistence(p))
        free = .false.
        free([vxg_mu, vxg_omega, vxg_alpha, vxg_theta, vxg_beta]) = .true.
        if (ncov > 0) free(vxg_gx) = .true.
        call vx_garch_fit(d, p, free, res)
        call vx_garch_filter(res%p, d, h, z, lday)
        do j = 1, n
            logh(j) = log(h(j)) + 2*dot_product(res%p%gx, xx(:, j))
        end do
    end subroutine fit_nagarch

    subroutine fit_rg(k, x, realized)
        integer, intent(in) :: k
        real(dp), intent(in) :: x(:)
        logical, intent(in) :: realized
        type(rg_params) :: s
        logical :: free(rg_np)
        real(dp) :: logh(n + 1), z(n), u(n), lr(n), lx(n), lvar

        lvar = log(sum(r**2)/n)
        s = rg_params()
        s%omega = (1 - s%beta)*lvar
        s%xi = sum(log(x))/n - s%phi*lvar
        free = .true.
        if (.not. realized) then
            s%gamma = 0
            free(rg_gamma) = .false.
        end if
        call rg_fit(r, x, s, free, rres(k), several=.true.)
        call rg_filter(rres(k)%p, r, x, logh, z, u, lr, lx)
        ll(:, k) = lr
        lh(:, k) = logh(:n)
        lr_tot(k) = rres(k)%loglik_r
        lx_tot(k) = rres(k)%loglik_x
        pers(k) = rres(k)%p%beta
        ! parameters of the return and variance equations (lambda, omega,
        ! beta, tau1, tau2, gamma) plus those of the measurement equation that
        ! the variance uses when gamma /= 0
        npar(k) = merge(rg_np, 5, realized)
    end subroutine fit_rg

    subroutine show_nagarch(res, name)
        type(vx_garch_result), intent(in) :: res
        character(*), intent(in) :: name
        integer :: j

        write(output_unit, '(/,a,a)') trim(name), ': parameter,value,se_robust'
        do j = 1, vxg_np
            if (.not. res%free(j)) cycle
            write(output_unit, '(i0,",",es12.4,",",es12.4)') j, res%value(j), res%se_cluster(j)
        end do
    end subroutine show_nagarch

    subroutine show_rg(res, name)
        type(rg_result), intent(in) :: res
        character(*), intent(in) :: name
        integer :: j

        write(output_unit, '(/,a,a,l1,a,i0)') trim(name), ': parameter,value,se_naive,se_robust (converged ', &
            res%converged, ', iterations ', res%iterations
        do j = 1, rg_np
            if (.not. res%free(j)) cycle
            write(output_unit, '(a,",",f10.4,",",f9.4,",",f9.4)') trim(rg_names(j)), res%value(j), &
                res%se_naive(j), res%se(j)
        end do
    end subroutine show_rg

    real(dp) function vuong(m) result(s)
        real(dp), intent(in) :: m(:)
        real(dp) :: a, v

        a = sum(m)/size(m)
        v = sum((m - a)**2)/size(m)
        s = 0
        if (v > 0) s = sum(m)/sqrt(size(m)*v)
    end function vuong

    pure real(dp) function corr(x, y) result(c)
        real(dp), intent(in) :: x(:), y(:)
        real(dp) :: mx, my

        mx = sum(x)/size(x)
        my = sum(y)/size(y)
        c = sum((x - mx)*(y - my))/sqrt(sum((x - mx)**2)*sum((y - my)**2))
    end function corr

    ! the sample: days in rv.csv whose SPY close and the previous one exist
    subroutine align()
        integer :: j, i, m, prev
        integer, allocatable :: keep(:), at(:)

        allocate(keep(nm), at(nm))
        i = 1
        n = 0
        do j = 1, nm
            do while (i <= size(idate))
                if (idate(i) >= rdate(j)) exit
                i = i + 1
            end do
            if (i > size(idate)) exit
            if (idate(i) /= rdate(j) .or. ispy(i) <= 0) cycle
            prev = i - 1
            do while (prev >= 1)
                if (ispy(prev) > 0) exit
                prev = prev - 1
            end do
            if (prev < 1) cycle
            n = n + 1
            keep(n) = j
            at(n) = i
        end do
        allocate(r(n), vixp(n), vixd(n))
        do m = 1, n
            i = at(m)
            prev = i - 1
            do while (ispy(prev) <= 0)
                prev = prev - 1
            end do
            r(m) = log(ispy(i)/ispy(prev))
            vixp(m) = ivix(prev)
            vixd(m) = ivix(i)
        end do
        rdate = rdate(keep(:n))
        rv5 = rv5(keep(:n))
        rk = rk(keep(:n))
    end subroutine align

    subroutine read_indices(file)
        character(*), intent(in) :: file
        character(len=4096) :: line
        character(len=64) :: f(32)
        integer :: u, io, nf, j, m, cap, ix(3)
        character(len=4), parameter :: want(3) = [character(len=4) :: 'Date', 'SPY', 'VIX']
        real(dp) :: lastvix

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the indices file'
        read(u, '(a)') line
        call split(line, f, nf)
        do j = 1, 3
            ix(j) = findloc([(trim(f(m)) == trim(want(j)), m = 1, nf)], .true., 1)
            if (ix(j) == 0) error stop 'indices file needs Date, SPY and VIX columns'
        end do
        cap = 16384
        allocate(idate(cap), ispy(cap), ivix(cap))
        lastvix = 0
        m = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, f, nf)
            m = m + 1
            if (m > cap) error stop 'too many rows'
            idate(m) = f(ix(1))(1:10)
            ispy(m) = 0
            if (len_trim(f(ix(2))) > 0) read(f(ix(2)), *) ispy(m)
            if (len_trim(f(ix(3))) > 0) read(f(ix(3)), *) lastvix
            ivix(m) = lastvix
        end do
        close(u)
        idate = idate(:m)
        ispy = ispy(:m)
        ivix = ivix(:m)
    end subroutine read_indices

    subroutine read_rv(file)
        character(*), intent(in) :: file
        character(len=4096) :: line
        character(len=64) :: f(32)
        integer :: u, io, nf, m, cap, i5, ik, j

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the rv file'
        read(u, '(a)') line
        call split(line, f, nf)
        i5 = findloc([(trim(f(j)) == 'rv5', j = 1, nf)], .true., 1)
        ik = findloc([(trim(f(j)) == 'rk', j = 1, nf)], .true., 1)
        if (i5 == 0 .or. ik == 0) error stop 'rv file needs date, rv5 and rk columns'
        cap = 16384
        allocate(rdate(cap), rv5(cap), rk(cap))
        m = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            call split(line, f, nf)
            m = m + 1
            if (m > cap) error stop 'too many rows'
            rdate(m) = f(1)(1:10)
            read(f(i5), *) rv5(m)
            read(f(ik), *) rk(m)
        end do
        close(u)
        nm = m
        rdate = rdate(:m)
        rv5 = rv5(:m)
        rk = rk(:m)
    end subroutine read_rv

    subroutine split(line, f, nf)
        character(*), intent(in) :: line
        character(len=64), intent(out) :: f(:)
        integer, intent(out) :: nf
        integer :: i, s

        nf = 0
        s = 1
        do i = 1, len_trim(line) + 1
            if (i > len_trim(line) .or. line(i:i) == ',') then
                nf = nf + 1
                if (nf > size(f)) return
                f(nf) = line(s:i - 1)
                s = i + 1
            end if
        end do
    end subroutine split
end program realized_garch_fit
