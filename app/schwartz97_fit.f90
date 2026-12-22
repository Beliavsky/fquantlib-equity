! Fit Schwartz (1997) commodity models 1, 2 or 3 by Kalman filter to a
! futures panel from tools/futures_panel.py.
!
! usage: schwartz97_fit panel.txt model [--harmonics K] [--start YYYY-MM-DD]
!            [--end YYYY-MM-DD] [--rate R] [--states out.csv]
!
! model 1: one-factor mean-reverting log spot; 2: spot and convenience
! yield (Gibson-Schwartz), constant rate R (default: the panel's mean short
! rate, else 0.05); 3: model 2 with the panel's short rate following a
! Vasicek process fitted first (a, m* = m, sigma3); rho13 and rho23 are set
! from the filtered state innovations of a first pass and the model refitted.
! --harmonics K (0-3) adds a seasonal sum_k c_k cos + d_k sin in the delivery
! month. Prints estimates with sandwich and Hessian standard errors, the
! log-likelihood, AIC and BIC, and per tenor the measurement s.d. and the
! mean and RMSE of the pricing errors at the filtered state.
program schwartz97_fit
    use qf_equity, only: dp
    use qf_schwartz97
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none
    character(len=512) :: path, arg, states_path
    character(len=10) :: first, last
    type(s97_panel) :: pn
    type(s97_params), allocatable :: st(:)
    type(s97_params) :: base
    type(s97_result) :: res
    integer :: model, nharm, i, k, na, nfree, ns
    real(dp) :: rate, a, m, s, r13, r23, ybar
    logical :: ok, have_rate
    logical, allocatable :: free(:)

    na = command_argument_count()
    if (na < 2) then
        write(error_unit, '(a)') 'usage: schwartz97_fit panel.txt model(1|2|3) [--harmonics K] [--start D] ' &
            //'[--end D] [--rate R] [--states out.csv]'
        error stop 1
    end if
    call get_command_argument(1, path)
    call get_command_argument(2, arg)
    read(arg, *) model
    if (model < 1 .or. model > 3) error stop 'model must be 1, 2 or 3'
    nharm = 0
    first = '0000-00-00'
    last = '9999-99-99'
    have_rate = .false.
    states_path = ''
    i = 3
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--harmonics')
            call get_command_argument(i + 1, arg)
            read(arg, *) nharm
        case ('--start')
            call get_command_argument(i + 1, first)
        case ('--end')
            call get_command_argument(i + 1, last)
        case ('--rate')
            call get_command_argument(i + 1, arg)
            read(arg, *) rate
            have_rate = .true.
        case ('--states')
            call get_command_argument(i + 1, states_path)
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    if (nharm < 0 .or. nharm > s97_max_harmonics) error stop 'harmonics must be 0 to 3'

    call s97_read_panel(path, pn, ok, first, last)
    if (.not. ok) error stop 'cannot read the panel'
    ybar = sum(pn%y(:, 1), mask=.not. ieee_is_nan(pn%y(:, 1)))/count(.not. ieee_is_nan(pn%y(:, 1)))
    if (.not. have_rate) then
        rate = 0.05_dp
        if (count(.not. ieee_is_nan(pn%r)) > 0) rate = sum(pn%r, mask=.not. ieee_is_nan(pn%r)) &
            /count(.not. ieee_is_nan(pn%r))
    end if
    if (model == 3 .and. any(ieee_is_nan(pn%r))) error stop 'model 3 needs a short rate on every date'

    write(output_unit, '(3a)') 'panel ', trim(path)
    write(output_unit, '(a,i0,a,i0,5a)') 'model ', model, ', seasonal harmonics ', nharm, ', dates ', &
        pn%date(1), ' to ', pn%date(pn%n), ''
    write(output_unit, '(a,i0,a,i0,a,i0)') 'dates ', pn%n, ', tenors ', pn%m, ', prices ', &
        count(.not. ieee_is_nan(pn%y))

    base%model = model
    base%nharm = nharm
    base%rate = rate
    allocate(base%me(pn%m))
    base%me = 0.02_dp
    if (model == 3) then
        call s97_vasicek_fit(pn%t, pn%r, a, m, s, ok)
        if (.not. ok) error stop 'Vasicek fit failed'
        base%a_r = a
        base%m_r = m
        base%sigma3 = s
        base%rho13 = 0
        base%rho23 = 0
        write(output_unit, '(a,3f10.5)') 'Vasicek short rate (held): a, m*, sigma3 ', a, m, s
    else if (model == 2) then
        write(output_unit, '(a,f8.5)') 'constant rate ', rate
    end if

    if (model == 1) then
        ns = 3
        allocate(st(ns))
        st = base
        st%alpha = ybar
        st%sigma1 = 0.3_dp
        st%lambda = 0
        st(1)%kappa = 0.3_dp
        st(2)%kappa = 1.0_dp
        st(3)%kappa = 0.1_dp
    else
        ns = 3
        allocate(st(ns))
        st = base
        st%mu = 0.1_dp
        st%alpha = 0.05_dp
        st%sigma1 = 0.35_dp
        st%sigma2 = 0.4_dp
        st%rho = 0.7_dp
        st%lambda = 0
        st(1)%kappa = 1.5_dp
        st(2)%kappa = 0.5_dp
        st(3)%kappa = 3.0_dp
    end if
    nfree = s97_size(model, nharm, pn%m)
    allocate(free(nfree))
    free = .true.
    call s97_fit(pn, st, free, res)
    if (model == 3) then
        call s97_rate_correlations(res%p, pn, r13, r23)
        write(output_unit, '(a,2f8.4,a,f12.3)') 'first pass rho13, rho23 (from filtered innovations) ', &
            r13, r23, '; log-likelihood', res%loglik
        st(1) = res%p
        st(1)%rho13 = r13
        st(1)%rho23 = r23
        call s97_fit(pn, st(1:1), free, res)
    end if
    call report(res)
    if (len_trim(states_path) > 0) call write_states(res%p, trim(states_path))

contains

    subroutine report(res)
        type(s97_result), intent(in) :: res
        real(dp) :: ll(pn%n), stt(2, pn%n), pe(pn%n, pn%m), inn(pn%n, pn%m), mt, me_, rm, ri
        integer :: j, cnt, kf
        logical :: good

        kf = count(res%free)
        write(output_unit, '(a,i0,a,l1)') 'BFGS iterations ', res%iterations, ', converged ', res%converged
        write(output_unit, '(a,f14.3,a,i0,a,i0)') 'log-likelihood ', res%loglik, '   parameters ', kf, &
            '   prices ', res%nvalues
        write(output_unit, '(a,f14.3,a,f14.3)') 'AIC ', -2*res%loglik + 2*kf, '   BIC ', &
            -2*res%loglik + kf*log(real(res%nvalues, dp))
        if (res%p%model == 3) write(output_unit, '(a,2f8.4)') 'rho13, rho23 (held) ', res%p%rho13, res%p%rho23
        write(output_unit, '(a)') 'parameter     estimate    se(sandwich)  se(Hessian)'
        do j = 1, size(res%value)
            write(output_unit, '(a10,3f13.5)') res%names(j), res%value(j), res%se(j), res%se_naive(j)
        end do
        if (res%p%model /= 1) write(output_unit, '(a,f10.5)') 'alpha^ = alpha - lambda/kappa ', &
            res%p%alpha - res%p%lambda/res%p%kappa
        if (res%p%model == 1) write(output_unit, '(a,f10.5,a,f10.3)') 'alpha* = alpha - lambda/kappa ', &
            res%p%alpha - res%p%lambda/res%p%kappa, ' (price ', exp(res%p%alpha - res%p%lambda/res%p%kappa)
        call s97_filter(res%p, pn, ll, good, state=stt, perr=pe, innov=inn)
        write(output_unit, '(a)') 'tenor  mean_tau   me(%)   pricing error mean(%)  rmse(%)   one-step rmse(%)'
        do j = 1, pn%m
            cnt = count(.not. ieee_is_nan(pe(2:, j)))
            mt = sum(pn%tau(2:, j), mask=.not. ieee_is_nan(pe(2:, j)))/max(cnt, 1)
            me_ = sum(pe(2:, j), mask=.not. ieee_is_nan(pe(2:, j)))/max(cnt, 1)
            rm = sqrt(sum(pe(2:, j)**2, mask=.not. ieee_is_nan(pe(2:, j)))/max(cnt, 1))
            ri = sqrt(sum(inn(2:, j)**2, mask=.not. ieee_is_nan(inn(2:, j)))/max(cnt, 1))
            write(output_unit, '(i5,f10.3,f9.3,f16.3,f15.3,f15.3)') j, mt, 100*res%p%me(j), 100*me_, 100*rm, 100*ri
        end do
    end subroutine report

    subroutine write_states(p, out)
        type(s97_params), intent(in) :: p
        character(len=*), intent(in) :: out
        real(dp) :: ll(pn%n), stt(2, pn%n)
        integer :: u, j
        logical :: good

        stt = 0
        call s97_filter(p, pn, ll, good, state=stt)
        open(newunit=u, file=out, status='replace', action='write')
        write(u, '(a)') 'date,X,delta,spot'
        do j = 1, pn%n
            write(u, '(a,",",f12.6,",",f12.6,",",f12.4)') pn%date(j), stt(1, j), stt(2, j), &
                exp(stt(1, j) + s97_seasonal(p, pn%t(j)))
        end do
        close(u)
        write(output_unit, '(2a)') 'wrote ', out
    end subroutine write_states
end program schwartz97_fit
