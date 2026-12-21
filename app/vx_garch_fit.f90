! Pooled GARCH of monthly VIX futures returns with a Samuelson maturity factor
! (qf_vx_garch).
!
!   vx_garch_fit panel.csv [c=0] [lo=5] [hi=250] [states=file.csv]
!
! panel.csv: tools/vx_panel.py output (date, expiry, monthly, days, price,
! ...). Returns are daily log changes of ln(F - c) of each monthly contract
! between consecutive trading dates of the panel (c = 0: ordinary log
! returns); those with lo <= days to expiry <= hi enter the likelihood, the
! earlier ones are a burn-in of each contract's state.
!
! Fits: constant variance (maturity factor only), constant variance with the
! level factor (F/20)^gamma, GARCH with normal and with Student t shocks, and
! GARCH with the level factor, and NAGARCH without and with the level
! factor; all but one with Student t shocks. For each:
! parameters with inverse-Hessian and date-clustered standard errors,
! persistence, half-life, the maturity factor against bucket volatilities,
! moments and autocorrelations of the standardized shocks, and how far the
! states of different contracts on one day agree (GARCH and level fit).
! states= writes date, contract, tau, ret, used, h, g, z for every return of
! the GARCH and level fit, g including the level factor.
program vx_garch_fit_app
    use iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_dates, only: iso_day
    use qf_vx_garch
    implicit none
    character(len=1024) :: arg, panel_file, states_file
    character(len=10), allocatable :: cal_text(:)
    integer, allocatable :: cal(:), pdate(:), pexp(:)
    real(dp), allocatable :: pdays(:), pprice(:)
    integer, allocatable :: rdate(:), rexp(:)
    real(dp), allocatable :: rtau(:), rret(:), rprice(:)
    real(dp) :: c_floor, lo, hi
    type(vx_garch_data) :: d
    type(vx_garch_params) :: p0, starts(3)
    type(vx_garch_result) :: rc, rn, rt, rcl, rtl, ra, ral
    logical :: free(vxg_np)
    integer :: i, k, np

    if (command_argument_count() < 1) error stop 'usage: vx_garch_fit panel.csv [c=0] [lo=5] [hi=250] [states=file]'
    call get_command_argument(1, panel_file)
    c_floor = 0
    lo = 5
    hi = 250
    states_file = ''
    do i = 2, command_argument_count()
        call get_command_argument(i, arg)
        k = index(arg, '=')
        if (k == 0) error stop 'arguments after the panel are key=value'
        select case (arg(:k - 1))
        case ('c')
            read(arg(k + 1:), *) c_floor
        case ('lo')
            read(arg(k + 1:), *) lo
        case ('hi')
            read(arg(k + 1:), *) hi
        case ('states')
            states_file = arg(k + 1:)
        case default
            error stop 'unknown argument'
        end select
    end do
    call read_panel(trim(panel_file))
    call make_returns()
    call vx_garch_set_data(rdate, rexp, rtau, rret, lo, hi, d, rprice)
    write(output_unit, '(a,a,a,f0.2,a,f0.0,a,f0.0,a)') 'panel ', trim(panel_file), '; returns of ln(F - ', c_floor, &
        '), ', lo, '-', hi, ' days to expiry in the likelihood'
    write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a)') 'returns ', d%n, ' (', count(d%used), ' used), ', d%ncontract, &
        ' contracts, ', d%ndate, ' dates'

    ! starting values
    p0%mu = 0
    block
        real(dp) :: v30
        v30 = sum(d%ret**2, mask=d%tau >= 22 .and. d%tau <= 36)/max(1, count(d%tau >= 22 .and. d%tau <= 36))
        p0%a_neg = 0.05_dp
        p0%a_pos = 0.10_dp
        p0%beta = 0.85_dp
        p0%omega = v30*(1 - vx_garch_persistence(p0))
    end block
    p0%k1 = 0.9_dp
    p0%k2 = 12
    p0%b = 1
    p0%rho = 1
    do k = 1, size(starts)
        starts(k) = p0
    end do
    starts(2)%k2 = 30
    starts(2)%b = 0.5_dp
    starts(3)%k2 = 5
    starts(3)%b = 2
    ! rho is held at 1: free fits put it on that bound (perfectly correlated
    ! factors, g a sum of two exponentials)
    free = .true.
    free(vxg_rho) = .false.
    free(vxg_gamma) = .false.
    free(vxg_gx:) = .false.

    p0%nu = 6
    p0%constant = .true.
    block
        type(vx_garch_params) :: sc(size(starts))
        sc = starts
        do k = 1, size(sc)
            sc(k)%omega = p0%omega/(1 - vx_garch_persistence(starts(k)))
        end do
        p0%omega = sc(1)%omega
        call vx_garch_fit(d, p0, free, rc, sc)
        free(vxg_gamma) = .true.
        call vx_garch_fit(d, p0, free, rcl, sc)
        free(vxg_gamma) = .false.
        p0%omega = starts(1)%omega
    end block
    p0%constant = .false.
    p0%nu = 0
    call vx_garch_fit(d, p0, free, rn, starts)
    p0%nu = 6
    do k = 1, size(starts)
        starts(k)%nu = 6
    end do
    call vx_garch_fit(d, p0, free, rt, starts)
    free(vxg_gamma) = .true.
    call vx_garch_fit(d, p0, free, rtl, starts)
    ! NAGARCH: same unconditional variance at the start
    block
        type(vx_garch_params) :: sa(size(starts))
        real(dp) :: hb
        sa = starts
        do k = 1, size(sa)
            hb = sa(k)%omega/(1 - vx_garch_persistence(sa(k)))
            sa(k)%kind = vxg_nagarch
            sa(k)%alpha = 0.12_dp
            sa(k)%theta = -1
            sa(k)%beta = 0.7_dp
            sa(k)%omega = hb*(1 - vx_garch_persistence(sa(k)))
        end do
        p0 = sa(1)
        free(vxg_gamma) = .false.
        call vx_garch_fit(d, p0, free, ra, sa)
        free(vxg_gamma) = .true.
        call vx_garch_fit(d, p0, free, ral, sa)
    end block

    write(output_unit, '(/,a)') 'fit,loglik,parameters,converged'
    write(output_unit, '(a,f0.1,a,i0,a,l1)') 'constant variance, t,', rc%loglik, ',', count(rc%free), ',', rc%converged
    write(output_unit, '(a,f0.1,a,i0,a,l1)') 'GARCH, normal,', rn%loglik, ',', count(rn%free), ',', rn%converged
    write(output_unit, '(a,f0.1,a,i0,a,l1)') 'GARCH, t,', rt%loglik, ',', count(rt%free), ',', rt%converged
    write(output_unit, '(a,f0.1,a,i0,a,l1)') 'level only, t,', rcl%loglik, ',', count(rcl%free), ',', rcl%converged
    write(output_unit, '(a,f0.1,a,i0,a,l1)') 'GARCH and level, t,', rtl%loglik, ',', count(rtl%free), ',', &
        rtl%converged
    write(output_unit, '(a,f0.1,a,i0,a,l1)') 'NAGARCH, t,', ra%loglik, ',', count(ra%free), ',', ra%converged
    write(output_unit, '(a,f0.1,a,i0,a,l1)') 'NAGARCH and level, t,', ral%loglik, ',', count(ral%free), ',', &
        ral%converged
    write(output_unit, '(a)') 'likelihood ratios (composite likelihood: not chi-squared, same-day returns are '// &
        'correlated; judge by the clustered standard errors)'
    write(output_unit, '(a,f0.1)') '  GARCH against constant variance: ', 2*(rt%loglik - rc%loglik)
    write(output_unit, '(a,f0.1)') '  level against constant variance: ', 2*(rcl%loglik - rc%loglik)
    write(output_unit, '(a,f0.1)') '  GARCH and level against level only: ', 2*(rtl%loglik - rcl%loglik)
    write(output_unit, '(a,f0.1)') '  GARCH and level against GARCH only: ', 2*(rtl%loglik - rt%loglik)
    write(output_unit, '(a,f0.1)') '  GARCH t against GARCH normal: ', 2*(rt%loglik - rn%loglik)
    write(output_unit, '(a,f0.1,a,f0.1)') '  NAGARCH minus GJR (same number of parameters), 2 x loglik: ', &
        2*(ra%loglik - rt%loglik), '; with level: ', 2*(ral%loglik - rtl%loglik)

    call report(ral, 'NAGARCH and level, Student t shocks')
    call report(ra, 'NAGARCH, Student t shocks')
    call report(rtl, 'GARCH and level, Student t shocks')
    call report(rt, 'GARCH, Student t shocks')
    call report(rcl, 'level only, Student t shocks')
    call report(rn, 'GARCH, normal shocks')
    call report(rc, 'constant variance, Student t shocks')
    call diagnostics(rc, 'constant variance, t', .false.)
    call diagnostics(rcl, 'level only, t', .false.)
    call diagnostics(rt, 'GARCH, t', .false.)
    call diagnostics(ra, 'NAGARCH, t', .false.)
    call diagnostics(ral, 'NAGARCH and level, t', .false.)
    call diagnostics(rtl, 'GARCH and level, t', .true.)
contains
    subroutine report(r, title)
        type(vx_garch_result), intent(in) :: r
        character(*), intent(in) :: title
        character(len=*), parameter :: dn(3) = [character(len=24) :: 'persistence', 'half-life (days)', &
            'vol at 30 days (annual)']
        integer :: j

        write(output_unit, '(/,a)') title
        write(output_unit, '(a)') 'parameter,value,se_naive,se_cluster'
        do j = 1, vxg_np
            if (.not. r%free(j)) cycle
            write(output_unit, '(a,3(",",es12.5))') trim(vxg_names(j)), r%value(j), r%se_naive(j), r%se_cluster(j)
        end do
        if (r%p%constant) then
            write(output_unit, '(a,3(",",es12.5))') trim(dn(3)), r%derived(3), r%derived_se_naive(3), &
                r%derived_se_cluster(3)
        else
            do j = 1, 3
                write(output_unit, '(a,3(",",es12.5))') trim(dn(j)), r%derived(j), r%derived_se_naive(j), &
                    r%derived_se_cluster(j)
            end do
        end if
    end subroutine report

    subroutine diagnostics(r, title, detail)
        type(vx_garch_result), intent(in) :: r
        character(*), intent(in) :: title
        logical, intent(in) :: detail
        real(dp), parameter :: edges(13) = [5, 15, 22, 29, 36, 50, 64, 85, 106, 127, 155, 183, 251]
        real(dp) :: h(d%n), z(d%n), ll(d%n), g(d%n), m1, m2, m3, m4, ac(5), sdl(d%ndate), lf(d%ndate), l4(d%ndate)
        logical :: inb(d%n)
        integer :: j, nb, u, i0, i1, cnt, nl
        integer, allocatable :: o(:)

        call vx_garch_filter(r%p, d, h, z, ll)
        g = [(vx_garch_g(r%p, d%tau(j))*(d%price(j)/vxg_fref)**r%p%gamma, j = 1, d%n)]
        write(output_unit, '(/,a,a)') 'maturity buckets: ', title
        write(output_unit, '(a)') 'days,n,sample_vol,model_vol,g_mid,mean_z2'
        do j = 1, size(edges) - 1
            inb = d%used .and. d%tau >= edges(j) .and. d%tau < edges(j + 1)
            nb = count(inb)
            if (nb == 0) cycle
            write(output_unit, '(f0.0,"-",f0.0,",",i0,4(",",f0.4))') edges(j), edges(j + 1) - 1, nb, &
                sqrt(252*sum(d%ret**2, mask=inb)/nb), sqrt(252*sum(g**2*h + r%p%mu**2, mask=inb)/nb), &
                vx_garch_g(r%p, 0.5_dp*(edges(j) + edges(j + 1))), sum(z**2, mask=inb)/nb
        end do
        ! by price: maturity-adjusted sample vol, sqrt(252 mean (r/g)^2), against
        ! the model's sqrt(252 mean ((F/20)^(2 gamma) h))
        write(output_unit, '(a,a)') 'price buckets: ', title
        write(output_unit, '(a)') 'price,n,sample_vol_at_30d,model_vol_at_30d,mean_z2'
        block
            real(dp), parameter :: fe(10) = [0, 13, 15, 17, 20, 23, 27, 32, 40, 1000]
            real(dp) :: g0(d%n)
            g0 = [(vx_garch_g(r%p, d%tau(j)), j = 1, d%n)]
            do j = 1, size(fe) - 1
                inb = d%used .and. d%price >= fe(j) .and. d%price < fe(j + 1)
                nb = count(inb)
                if (nb == 0) cycle
                write(output_unit, '(f0.0,"-",f0.0,",",i0,3(",",f0.4))') fe(j), fe(j + 1), nb, &
                    sqrt(252*sum((d%ret/g0)**2, mask=inb)/nb), &
                    sqrt(252*sum((d%price/vxg_fref)**(2*r%p%gamma)*h, mask=inb)/nb), sum(z**2, mask=inb)/nb
            end do
        end block
        nb = count(d%used)
        m1 = sum(z, mask=d%used)/nb
        m2 = sum((z - m1)**2, mask=d%used)/nb
        m3 = sum((z - m1)**3, mask=d%used)/nb/m2**1.5_dp
        m4 = sum((z - m1)**4, mask=d%used)/nb/m2**2 - 3
        ! autocorrelation of z^2 within contracts, lags 1-5
        allocate(o(d%n))
        o = [(j, j = 1, d%n)]
        call order_by_contract(o)
        call acf_z2(o, z, ac)
        write(output_unit, '(a,4(",",f0.3),a,5(",",f0.3))') 'standardized shocks: mean, variance, skewness, '// &
            'excess kurtosis', m1, m2, m3, m4, '; autocorrelation of z^2 within contracts, lags 1-5', ac
        if (.not. r%p%constant) then
        block
            real(dp) :: pe, sneg, spos
            sneg = sum(z**2, mask=d%used .and. z < 0)/nb
            spos = sum(z**2, mask=d%used .and. z >= 0)/nb
            pe = r%p%beta + r%p%a_neg*sneg + r%p%a_pos*spos
            if (r%p%kind == vxg_nagarch) pe = r%p%beta + r%p%alpha*sum((z - r%p%theta)**2, mask=d%used)/nb
            write(output_unit, '(a,2(",",f0.3),a,f0.4,a,f0.2,a)') 'E[z^2; z < 0], E[z^2; z >= 0] of the shocks', &
                sneg, spos, '; persistence with them ', pe, ' (half-life ', log(0.5_dp)/log(pe), ' days)'
        end block
        end if
        if (.not. detail) return
        ! agreement of the states of different contracts on one day
        cnt = 0
        nl = 0
        i0 = 1
        do while (i0 <= d%n)
            i1 = i0
            do while (i1 < d%n)
                if (d%day(i1 + 1) /= d%day(i0)) exit
                i1 = i1 + 1
            end do
            block
                real(dp) :: lh(i1 - i0 + 1), mm
                integer :: nn
                logical :: us(i1 - i0 + 1)
                us = d%used(i0:i1)
                nn = count(us)
                if (nn >= 4) then
                    lh(:nn) = pack(log(h(i0:i1)), us)
                    mm = sum(lh(:nn))/nn
                    cnt = cnt + 1
                    sdl(cnt) = sqrt(sum((lh(:nn) - mm)**2)/(nn - 1))
                    nl = nl + 1
                    lf(nl) = lh(1)
                    l4(nl) = lh(4)
                end if
            end block
            i0 = i1 + 1
        end do
        call sort_r(sdl(:cnt))
        write(output_unit, '(a,i0,a,3(",",f0.3),a,f0.4)') 'same-day spread of log h across contracts (', cnt, &
            ' days with >= 4 contracts): median, 90%, max', sdl(max(1, cnt/2)), sdl(max(1, (9*cnt)/10)), sdl(cnt), &
            '; correlation over days of log h of the 1st and 4th contracts', corr(lf(:nl), l4(:nl))
        if (len_trim(states_file) > 0) then
            open(newunit=u, file=trim(states_file), status='replace', action='write')
            write(u, '(a)') 'date,contract,tau,ret,used,h,g,z'
            do j = 1, d%n
                write(u, '(a,",",i0,",",f0.0,",",es14.6,",",i0,",",es14.6,",",f0.5,",",f0.5)') date_text(d%date(j)), &
                    d%contract(j), d%tau(j), d%ret(j), merge(1, 0, d%used(j)), h(j), g(j), z(j)
            end do
            close(u)
            write(output_unit, '(a,a)') 'states written to ', trim(states_file)
        end if
    end subroutine diagnostics

    subroutine acf_z2(o, z, ac)
        integer, intent(in) :: o(:)
        real(dp), intent(in) :: z(:)
        real(dp), intent(out) :: ac(:)
        real(dp) :: m, v, s
        integer :: j, lag, n2, a, b

        m = sum(z**2, mask=d%used)/count(d%used)
        v = sum((z**2 - m)**2, mask=d%used)/count(d%used)
        do lag = 1, size(ac)
            s = 0
            n2 = 0
            do j = lag + 1, size(o)
                a = o(j - lag)
                b = o(j)
                if (d%contract(a) /= d%contract(b)) cycle
                if (.not. (d%used(a) .and. d%used(b))) cycle
                s = s + (z(a)**2 - m)*(z(b)**2 - m)
                n2 = n2 + 1
            end do
            ac(lag) = s/max(n2, 1)/v
        end do
    end subroutine acf_z2

    ! order positions by (contract, date)
    subroutine order_by_contract(o)
        integer, intent(inout) :: o(:)
        integer :: cnt(0:d%ncontract), j, pos(d%ncontract), tmp(size(o))

        cnt = 0
        do j = 1, d%n
            cnt(d%contract(j)) = cnt(d%contract(j)) + 1
        end do
        pos(1) = 1
        do j = 2, d%ncontract
            pos(j) = pos(j - 1) + cnt(j - 1)
        end do
        do j = 1, d%n
            tmp(pos(d%contract(j))) = j
            pos(d%contract(j)) = pos(d%contract(j)) + 1
        end do
        o = tmp
    end subroutine order_by_contract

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

    function date_text(dn) result(s)
        integer, intent(in) :: dn
        character(len=10) :: s
        integer :: lo2, hi2, mid

        lo2 = 1
        hi2 = size(cal)
        do while (lo2 < hi2)
            mid = (lo2 + hi2)/2
            if (cal(mid) < dn) then
                lo2 = mid + 1
            else
                hi2 = mid
            end if
        end do
        s = cal_text(lo2)
    end function date_text

    ! monthly contracts only
    subroutine read_panel(file)
        character(*), intent(in) :: file
        character(len=512) :: line
        character(len=10) :: ds, es
        real(dp) :: days, price
        integer :: u, io, monthly, n, cap

        open(newunit=u, file=file, status='old', action='read', iostat=io)
        if (io /= 0) error stop 'cannot open the panel'
        read(u, '(a)') line
        cap = 1024
        allocate(pdate(cap), pexp(cap), pdays(cap), pprice(cap), cal(0), cal_text(0))
        n = 0
        do
            read(u, '(a)', iostat=io) line
            if (io /= 0) exit
            read(line, *, iostat=io) ds, es, monthly, days, price
            if (io /= 0) error stop 'bad panel row'
            if (size(cal) == 0) then
                cal = [iso_day(ds)]
                cal_text = [ds]
            else if (iso_day(ds) /= cal(size(cal))) then
                if (iso_day(ds) < cal(size(cal))) error stop 'panel not sorted by date'
                cal = [cal, iso_day(ds)]
                cal_text = [cal_text, ds]
            end if
            if (monthly /= 1) cycle
            n = n + 1
            if (n > cap) then
                cap = 2*cap
                pdate = [pdate, (0, k = 1, cap - size(pdate))]
                pexp = [pexp, (0, k = 1, cap - size(pexp))]
                pdays = [pdays, (0.0_dp, k = 1, cap - size(pdays))]
                pprice = [pprice, (0.0_dp, k = 1, cap - size(pprice))]
            end if
            pdate(n) = iso_day(ds)
            pexp(n) = iso_day(es)
            pdays(n) = days
            pprice(n) = price
        end do
        close(u)
        np = n
        pdate = pdate(:n)
        pexp = pexp(:n)
        pdays = pdays(:n)
        pprice = pprice(:n)
    end subroutine read_panel

    ! returns within each contract between consecutive trading dates
    subroutine make_returns()
        integer, allocatable :: o(:), rk(:)
        integer :: j, a, b, cnt

        allocate(rk(np))
        do j = 1, np
            rk(j) = findloc(cal, pdate(j), 1)
        end do
        o = [(j, j = 1, np)]
        call vx_garch_sort2(pexp, pdate, o)
        allocate(rdate(np), rexp(np), rtau(np), rret(np), rprice(np))
        cnt = 0
        do j = 2, np
            a = o(j - 1)
            b = o(j)
            if (pexp(a) /= pexp(b) .or. rk(b) - rk(a) /= 1) cycle
            if (min(pprice(a), pprice(b)) <= c_floor) cycle
            cnt = cnt + 1
            rdate(cnt) = pdate(a)
            rexp(cnt) = pexp(a)
            rtau(cnt) = pdays(a)
            rret(cnt) = log((pprice(b) - c_floor)/(pprice(a) - c_floor))
            rprice(cnt) = pprice(a)
        end do
        rdate = rdate(:cnt)
        rexp = rexp(:cnt)
        rtau = rtau(:cnt)
        rret = rret(:cnt)
        rprice = rprice(:cnt)
    end subroutine make_returns
end program vx_garch_fit_app
