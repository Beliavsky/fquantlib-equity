! Fit the dynamic Nelson-Siegel commodity curve model (qf_commodity_dns) by
! Kalman filter to a futures panel from tools/futures_panel.py.
!
! usage: commodity_dns_fit panel.txt [--seasonal none|monthly] [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!            [--holdout j1,j2,...] [--forecast H] [--states out.csv]
!
! Prints the estimates with sandwich and Hessian standard errors, the
! log-likelihood, AIC and BIC (comparable with commodity_nf_fit on the same
! panel and dates), the hump location of the curvature loading, the
! seasonal by delivery month, and per tenor the pricing errors. --holdout
! prices tenors out of sample at the filtered state. --forecast H prints,
! from the last date, the forecast H weeks ahead of each contract in the
! panel that is still trading then: median price exp(mean) and a 90%
! interval exp(mean -+ 1.645 sd) (state and process uncertainty).
! --states writes date, L, S, C to a CSV file.
program commodity_dns_fit
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_commodity_nf, only: cnf_panel_months
    use qf_commodity_dns
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none
    character(len=512) :: path, arg, states_path, holdout
    character(len=10) :: first, last
    character(len=16) :: seasonal
    type(s97_panel) :: pn
    type(dns_params) :: st(3)
    type(dns_result) :: res
    integer :: na, i, k, nfc
    logical, allocatable :: use(:)
    logical :: ok
    real(dp), parameter :: decays(3) = [0.7_dp, 1.5_dp, 4.0_dp]

    na = command_argument_count()
    if (na < 1) then
        write(error_unit, '(a)') 'usage: commodity_dns_fit panel.txt [--seasonal none|monthly] [--start D] [--end D] ' &
            //'[--holdout j1,j2] [--forecast H] [--states out.csv]'
        error stop 1
    end if
    call get_command_argument(1, path)
    seasonal = 'none'
    first = '0000-00-00'
    last = '9999-99-99'
    holdout = ''
    states_path = ''
    nfc = 0
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--seasonal')
            call get_command_argument(i + 1, seasonal)
        case ('--start')
            call get_command_argument(i + 1, first)
        case ('--end')
            call get_command_argument(i + 1, last)
        case ('--holdout')
            call get_command_argument(i + 1, holdout)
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
    if (seasonal /= 'none' .and. seasonal /= 'monthly') error stop 'seasonal must be none or monthly'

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
    do k = 1, 3
        st(k) = dns_init(pn%m, seasonal == 'monthly', cnf_panel_months(pn))
        st(k)%decay = decays(k)
    end do

    write(output_unit, '(3a)') 'panel ', trim(path)
    write(output_unit, '(3a)') 'dynamic Nelson-Siegel, seasonal ', trim(seasonal)
    write(output_unit, '(a,i0,5a)') 'dates ', pn%n, ' (', pn%date(1), ' to ', pn%date(pn%n), ')'
    write(output_unit, '(a,i0,a,i0)') 'tenors ', pn%m, ', held out ', count(.not. use)
    call dns_fit(pn, st, use, res)
    call report(res)
    if (nfc > 0) call forecast(res%p, nfc)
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
        type(dns_result), intent(in) :: res
        real(dp) :: ll(pn%n), pe(pn%n, pn%m), inn(pn%n, pn%m), mt, me_, rm, ri, g1, g2, tb, best
        integer :: jj, cnt, kf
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
        ! curvature loading peaks where d g2/d tau = 0
        best = -1
        tb = 0
        do jj = 1, 2000
            call dns_loadings(res%p%decay, jj*0.005_dp, g1, g2)
            if (g2 > best) then
                best = g2
                tb = jj*0.005_dp
            end if
        end do
        write(output_unit, '(a,f7.3,a,f6.3,a)') 'curvature loading peaks at tau ', tb, ' years (', best, ')'
        write(output_unit, '(2(a,f8.3),a)') 'half-lives: slope ', log(2.0_dp)/res%p%kappa(2), &
            ' years, curvature ', log(2.0_dp)/res%p%kappa(3), ' years'
        if (res%p%monthly) then
            write(output_unit, '(a)') 'seasonal by delivery month, % (exp(s) - 1):'
            write(output_unit, '(12(1x,a7))') (mon(jj), jj = 1, 12)
            write(output_unit, '(12f8.2)') (100*(exp(dns_seasonal(res%p, (jj - 0.5_dp)/12)) - 1), jj = 1, 12)
        end if
        call dns_filter(res%p, pn, use, ll, good, perr=pe, innov=inn)
        write(output_unit, '(a)') 'tenor  mean_tau   me(%)   error mean(%)  rmse(%)  one-step rmse(%)'
        do jj = 1, pn%m
            cnt = count(.not. ieee_is_nan(pe(2:, jj)))
            mt = sum(pn%tau(2:, jj), mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1)
            me_ = sum(pe(2:, jj), mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1)
            rm = sqrt(sum(pe(2:, jj)**2, mask=.not. ieee_is_nan(pe(2:, jj)))/max(cnt, 1))
            ri = sqrt(sum(inn(2:, jj)**2, mask=.not. ieee_is_nan(inn(2:, jj)))/max(cnt, 1))
            if (use(jj)) then
                write(output_unit, '(i5,f10.3,f9.3,f14.3,f10.3,f13.3)') jj, mt, 100*res%p%me(jj), 100*me_, &
                    100*rm, 100*ri
            else
                write(output_unit, '(i5,f10.3,a9,f14.3,f10.3,a)') jj, mt, '  held', 100*me_, 100*rm, &
                    '    out of sample'
            end if
        end do
    end subroutine report

    subroutine forecast(p, weeks)
        type(dns_params), intent(in) :: p
        integer, intent(in) :: weeks
        real(dp) :: ll(pn%n), stt(3, pn%n), pc(3, 3, pn%n), h, mean, sd
        integer :: jj, n
        logical :: good

        call dns_filter(p, pn, use, ll, good, state=stt, pcov=pc)
        n = pn%n
        h = weeks/52.0_dp
        write(output_unit, '(a,i0,3a)') 'forecast ', weeks, ' weeks ahead from ', pn%date(n), &
            ' (median and 90% interval of each contract''s price)'
        write(output_unit, '(a)') 'tenor     tau    t_del      price     median      lower      upper'
        do jj = 1, pn%m
            if (ieee_is_nan(pn%y(n, jj))) cycle
            call dns_forecast(p, stt(:, n), pc(:, :, n), h, pn%tau(n, jj), pn%tdel(n, jj), mean, sd)
            if (ieee_is_nan(mean)) then
                write(output_unit, '(i5,f8.3,f9.3,f11.4,a)') jj, pn%tau(n, jj), pn%tdel(n, jj), exp(pn%y(n, jj)), &
                    '   expires before the horizon'
            else
                write(output_unit, '(i5,f8.3,f9.3,4f11.4)') jj, pn%tau(n, jj), pn%tdel(n, jj), exp(pn%y(n, jj)), &
                    exp(mean), exp(mean - 1.645_dp*sd), exp(mean + 1.645_dp*sd)
            end if
        end do
    end subroutine forecast

    subroutine write_states(p, out)
        type(dns_params), intent(in) :: p
        character(len=*), intent(in) :: out
        real(dp) :: ll(pn%n), stt(3, pn%n)
        integer :: u, jj
        logical :: good

        call dns_filter(p, pn, use, ll, good, state=stt)
        open(newunit=u, file=out, status='replace', action='write')
        write(u, '(a)') 'date,L,S,C'
        do jj = 1, pn%n
            write(u, '(a,3(",",f12.6))') pn%date(jj), stt(:, jj)
        end do
        close(u)
        write(output_unit, '(2a)') 'wrote ', out
    end subroutine write_states
end program commodity_dns_fit
