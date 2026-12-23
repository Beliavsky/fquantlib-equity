! Fit the two-commodity Gaussian futures model (qf_commodity_pair) to two
! futures panels from tools/futures_panel.py, joined on common dates.
!
! usage: commodity_pair_fit panelA panelB separate|common NA NB
!            [--seasonal-a] [--seasonal-b] [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!            [--holdout j1,j2,...] [--starts S] [--options D] [--weight-b W]
!
! separate: each commodity has a random walk and NA-1 (NB-1) OU factors, all
! correlated. common: one shared random walk (loading 1 on A, b on B, B level
! c_B) plus NA-1 OU factors of A and NB-1 of B, so B - b A is stationary
! (cointegration). --seasonal-a/-b: a monthly delivery-month seasonal for
! that commodity. --holdout: joined columns (A's tenors first) priced out of
! sample. Prints the estimates, log-likelihood, AIC and BIC, per tenor
! pricing errors, and for each pair of matched tenors (A's j-th, B's j-th)
! the model correlation of weekly log futures changes against the sample
! correlation over weeks when neither contract rolled. --options D prices,
! from the last date, spread calls on W F_B - F_A for each pair of matched
! tenors at the current spread, expiring D days before the earlier of the
! two last trading days (exact quadrature and Kirk, qf_commodity_options);
! W (default 1) converts units, e.g. 0.42 for heating oil in cents per
! gallon against crude in dollars per barrel.
program commodity_pair_fit
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_commodity_nf, only: cnf_panel_months
    use qf_commodity_pair
    use qf_commodity_options
    use qf_equity, only: qf_call
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none
    character(len=512) :: path_a, path_b, arg, holdout
    character(len=10) :: first, last
    type(s97_panel) :: pa, pb, pn
    type(cp_params), allocatable :: st(:)
    type(cp_params) :: base
    type(cp_result) :: res
    integer :: spec, na_, nb_, na, i, k, nstart, j, nopt
    real(dp) :: wb
    logical :: ok, season(2), mo(12, 2)
    logical, allocatable :: use(:)
    real(dp), parameter :: kscale(3) = [1.0_dp, 0.4_dp, 2.5_dp]

    na = command_argument_count()
    if (na < 5) then
        write(error_unit, '(a)') 'usage: commodity_pair_fit panelA panelB separate|common NA NB [--seasonal-a] ' &
            //'[--seasonal-b] [--start D] [--end D] [--holdout j1,j2] [--starts S]'
        error stop 1
    end if
    call get_command_argument(1, path_a)
    call get_command_argument(2, path_b)
    call get_command_argument(3, arg)
    if (trim(arg) == 'separate') then
        spec = cp_separate
    else if (trim(arg) == 'common') then
        spec = cp_common
    else
        error stop 'specification must be separate or common'
    end if
    call get_command_argument(4, arg)
    read(arg, *) na_
    call get_command_argument(5, arg)
    read(arg, *) nb_
    if (na_ < 1 .or. nb_ < 1 .or. na_ > 3 .or. nb_ > 3) error stop 'NA and NB must be 1 to 3'
    season = .false.
    first = '0000-00-00'
    last = '9999-99-99'
    holdout = ''
    nstart = 1
    nopt = -1
    wb = 1
    i = 6
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--seasonal-a')
            season(1) = .true.
            i = i + 1
            cycle
        case ('--seasonal-b')
            season(2) = .true.
            i = i + 1
            cycle
        case ('--start')
            call get_command_argument(i + 1, first)
        case ('--end')
            call get_command_argument(i + 1, last)
        case ('--holdout')
            call get_command_argument(i + 1, holdout)
        case ('--options')
            call get_command_argument(i + 1, arg)
            read(arg, *) nopt
        case ('--weight-b')
            call get_command_argument(i + 1, arg)
            read(arg, *) wb
        case ('--starts')
            call get_command_argument(i + 1, arg)
            read(arg, *) nstart
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    nstart = max(1, min(3, nstart))

    call s97_read_panel(path_a, pa, ok, first, last)
    if (.not. ok) error stop 'cannot read panel A'
    call s97_read_panel(path_b, pb, ok, first, last)
    if (.not. ok) error stop 'cannot read panel B'
    call cp_join(pa, pb, pn, ok)
    if (.not. ok) error stop 'the panels have too few common dates'
    allocate(use(pn%m))
    use = .true.
    if (len_trim(holdout) > 0) call parse_holdout(holdout, use)
    mo(:, 1) = cnf_panel_months(pa)
    mo(:, 2) = cnf_panel_months(pb)
    base = cp_init(spec, na_, nb_, pa%m, pb%m, season, mo)
    base%sigma = 0.3_dp
    allocate(st(nstart))
    do k = 1, nstart
        st(k) = base
        do j = 1, cp_nfactors(base)
            if (.not. cp_is_rw(base, j)) st(k)%kappa(j) = base%kappa(j)*kscale(k)
        end do
    end do

    write(output_unit, '(4a)') 'A: ', trim(path_a), '   B: ', trim(path_b)
    write(output_unit, '(a,a,a,i0,a,i0,a,2l2)') 'specification ', merge('separate', 'common  ', spec == cp_separate), &
        ', factors A ', na_, ', B ', nb_, ', seasonal A, B', season
    write(output_unit, '(a,i0,5a,i0,a,i0,a,i0)') 'common dates ', pn%n, ' (', pn%date(1), ' to ', pn%date(pn%n), &
        '), tenors A ', pa%m, ', B ', pb%m, ', held out ', count(.not. use)
    call cp_fit(pn, st, use, res)
    call report(res)
    if (nopt >= 0) call options(res%p, nopt)

contains

    subroutine options(p, lead)
        type(cp_params), intent(in) :: p
        integer, intent(in) :: lead
        real(dp) :: ll(pn%n), stt(cp_max_k, pn%n), t, r, ta, tb, te, fa, fb, ks
        type(cno_spread_result) :: sr
        integer :: jj, n
        logical :: good

        stt = 0
        call cp_filter(p, pn, use, ll, good, state=stt)
        n = pn%n
        t = pn%t(n)
        r = pn%r(n)
        if (r /= r) r = 0
        write(output_unit, '(a,f8.4,a,i0,3a)') 'spread calls on ', wb, ' F_B - F_A at the current spread, expiring ', &
            lead, ' days before the earlier last trade, from ', pn%date(n), ':'
        write(output_unit, '(a)') 'tenor   tau_A   tau_B      F_A     W F_B    strike     price      Kirk   ' &
            //'sd_A    sd_B    corr'
        do jj = 1, min(pa%m, pb%m)
            if (ieee_is_nan(pn%y(n, jj)) .or. ieee_is_nan(pn%y(n, pa%m + jj))) cycle
            ta = t + pn%tau(n, jj)
            tb = t + pn%tau(n, pa%m + jj)
            te = min(ta, tb) - lead/365.0_dp
            if (te <= t) cycle
            fa = exp(pn%y(n, jj))
            fb = wb*exp(pn%y(n, pa%m + jj))
            ks = fb - fa
            sr = cpo_spread(p, stt(:, n), t, te, 2, tb, pn%tdel(n, pa%m + jj), 1, ta, pn%tdel(n, jj), qf_call, ks, &
                exp(-r*(te - t)), wb, 1.0_dp, fut1=fb/wb, fut2=fa)
            write(output_unit, '(i5,2f8.3,6f10.4,3f8.4)') jj, ta - t, tb - t, fa, fb, ks, sr%price, sr%kirk, &
                sr%sd2, sr%sd1, sr%rho
        end do
        write(output_unit, '(a)') '(quoted futures prices; model variances and correlation)'
    end subroutine options


    subroutine parse_holdout(s0, use)
        character(len=*), intent(in) :: s0
        logical, intent(inout) :: use(:)
        character(len=len(s0)) :: s
        integer :: vals(64), nv, io, jj

        s = s0
        do jj = 1, len_trim(s)
            if (s(jj:jj) == ',') s(jj:jj) = ' '
        end do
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
    end subroutine parse_holdout

    subroutine report(res)
        type(cp_result), intent(in) :: res
        real(dp) :: ll(pn%n), pe(pn%n, pn%m), mt, me_, rm, ta, tb, cov, va, vb, sab, saa, sbb, xa, xb
        integer :: jj, cnt, kf, kk, ii, nw
        logical :: good

        kf = count(res%free)
        write(output_unit, '(a,i0,a,l1)') 'BFGS iterations ', res%iterations, ', converged ', res%converged
        write(output_unit, '(a,f14.3,a,i0,a,i0)') 'log-likelihood ', res%loglik, '   parameters ', kf, &
            '   prices ', res%nvalues
        write(output_unit, '(a,f14.3,a,f14.3)') 'AIC ', -2*res%loglik + 2*kf, '   BIC ', &
            -2*res%loglik + kf*log(real(res%nvalues, dp))
        write(output_unit, '(a)') 'parameter       estimate   se(sandwich)  se(Hessian)   (* shared, A, B: owner)'
        do jj = 1, size(res%value)
            if (.not. res%free(jj)) cycle
            write(output_unit, '(a12,3f13.5)') res%names(jj), res%value(jj), res%se(jj), res%se_naive(jj)
        end do
        do kk = 1, cp_nfactors(res%p)
            if (.not. cp_is_rw(res%p, kk)) write(output_unit, '(a,i0,a,f8.3,a)') 'half-life of factor ', kk, ': ', &
                log(2.0_dp)/res%p%kappa(kk), ' years'
        end do
        call cp_filter(res%p, pn, use, ll, good, perr=pe)
        write(output_unit, '(a)') 'column  commodity tenor  mean_tau   me(%)   error mean(%)  rmse(%)'
        do jj = 1, pn%m
            cnt = count(.not. ieee_is_nan(pe(2:, jj)))
            mt = sum(pn%tau(2:, jj), mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1)
            me_ = sum(pe(2:, jj), mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1)
            rm = sqrt(sum(pe(2:, jj)**2, mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1))
            if (use(jj)) then
                write(output_unit, '(i6,a10,i6,f10.3,f9.3,f15.3,f10.3)') jj, merge('A', 'B', jj <= pa%m), &
                    merge(jj, jj - pa%m, jj <= pa%m), mt, 100*res%p%me(jj), 100*me_, 100*rm
            else
                write(output_unit, '(i6,a10,i6,f10.3,a9,f15.3,f10.3,a)') jj, merge('A', 'B', jj <= pa%m), &
                    merge(jj, jj - pa%m, jj <= pa%m), mt, '   held', 100*me_, 100*rm, '   out of sample'
            end if
        end do
        write(output_unit, '(a)') 'matched tenors: correlation of weekly log futures changes, model and sample'
        write(output_unit, '(a)') ' tenor  tau_A   tau_B   model   sample   weeks'
        do jj = 1, min(pa%m, pb%m)
            ta = sum(pn%tau(:, jj), mask=.not. ieee_is_nan(pn%y(:, jj)))/max(1, count(.not. ieee_is_nan(pn%y(:, jj))))
            tb = sum(pn%tau(:, pa%m + jj), mask=.not. ieee_is_nan(pn%y(:, pa%m + jj))) &
                /max(1, count(.not. ieee_is_nan(pn%y(:, pa%m + jj))))
            call cp_return_cov(res%p, ta, tb, cov, va, vb)
            sab = 0
            saa = 0
            sbb = 0
            nw = 0
            do ii = 2, pn%n
                if (any(ieee_is_nan([pn%y(ii, jj), pn%y(ii - 1, jj), pn%y(ii, pa%m + jj), pn%y(ii - 1, pa%m + jj)]))) cycle
                if (abs(pn%tdel(ii, jj) - pn%tdel(ii - 1, jj)) > 1.0e-6_dp) cycle
                if (abs(pn%tdel(ii, pa%m + jj) - pn%tdel(ii - 1, pa%m + jj)) > 1.0e-6_dp) cycle
                xa = pn%y(ii, jj) - pn%y(ii - 1, jj)
                xb = pn%y(ii, pa%m + jj) - pn%y(ii - 1, pa%m + jj)
                sab = sab + xa*xb
                saa = saa + xa*xa
                sbb = sbb + xb*xb
                nw = nw + 1
            end do
            write(output_unit, '(i5,2f8.3,2f9.3,i8)') jj, ta, tb, cov/sqrt(va*vb), sab/sqrt(max(saa*sbb, tiny(1.0_dp))), nw
        end do
    end subroutine report
end program commodity_pair_fit
