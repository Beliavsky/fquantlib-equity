! Schwartz-Smith two-factor model with jumps in the short-term and long-term
! factors (Dempster, Medova and Tang, SSRN 2637567) and a two-state
! volatility regime as the heavy-tailed alternative without jumps, fitted by
! the Gaussian-sum filter of qf_ss_jump to a daily (or weekly) futures panel.
!
! usage: commodity_ss_jump panel.txt [--start YYYY-MM-DD] [--end YYYY-MM-DD]
!            [--models g,x,p,xp,r,rxp] [--xjump gauss|dexp] [--seasonal] [--top N] [--no-se]
!            [--states out.csv] [--lambda-max L]
!
! Models: g Gaussian (Schwartz-Smith); x jumps in the short-term factor; p
! jumps in the long-term factor; xp both; r two volatility regimes, no
! jumps; rxp regimes and both jumps. --xjump sets the short-term jump size:
! gauss (default) or dexp, the paper's double exponential. --seasonal adds
! a delivery-month seasonal to ln F. Prints each fit (estimates with sandwich
! standard errors unless --no-se), a comparison (log-likelihood, LR
! against g, AIC, BIC), Vuong z statistics of the per-date log-likelihoods
! for the non-nested pairs, the expected number of jumps a year, and the N
! (default 10) dates with the highest posterior probability of a jump in
! each factor, with the day's log change of the first and last contract
! and of the filtered factors. --states writes date, filtered x and p and
! the jump and regime probabilities of the last jump model fitted.
! --lambda-max bounds both jump intensities (a year; default 50, 0 for no
! bound): unbounded daily fits put about two "jumps" a day in each factor.
program commodity_ss_jump
    use qf_equity, only: dp
    use qf_schwartz97, only: s97_panel, s97_read_panel
    use qf_ss_jump
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
    implicit none

    character(len=512) :: path, arg, models, states_path
    character(len=10) :: first, last
    type(s97_panel) :: pn
    integer :: na, i, xkind, ntop, nm, k
    logical :: ok, seasonal, no_se
    logical, allocatable :: use(:)
    character(len=4) :: mlist(6)
    type(ssj_result) :: fits(6)
    logical :: done(6)
    real(dp) :: years, lmax

    na = command_argument_count()
    if (na < 1) then
        write(error_unit, '(a)') 'usage: commodity_ss_jump panel.txt [--start D] [--end D] [--models g,x,p,xp,r,rxp] ' &
            //'[--xjump gauss|dexp] [--seasonal] [--top N] [--no-se] [--states out.csv] [--lambda-max L]'
        error stop 1
    end if
    call get_command_argument(1, path)
    first = '0000-00-00'
    last = '9999-99-99'
    models = 'g,x,p,xp,r,rxp'
    xkind = ssj_gauss
    seasonal = .false.
    no_se = .false.
    ntop = 10
    lmax = 50
    states_path = ''
    i = 2
    do while (i <= na)
        call get_command_argument(i, arg)
        select case (trim(arg))
        case ('--seasonal')
            seasonal = .true.
            i = i + 1
            cycle
        case ('--no-se')
            no_se = .true.
            i = i + 1
            cycle
        case ('--start')
            call get_command_argument(i + 1, first)
        case ('--end')
            call get_command_argument(i + 1, last)
        case ('--models')
            call get_command_argument(i + 1, models)
        case ('--xjump')
            call get_command_argument(i + 1, arg)
            select case (trim(arg))
            case ('gauss')
                xkind = ssj_gauss
            case ('dexp')
                xkind = ssj_dexp
            case default
                error stop '--xjump gauss|dexp'
            end select
        case ('--top')
            call get_command_argument(i + 1, arg)
            read(arg, *) ntop
        case ('--states')
            call get_command_argument(i + 1, states_path)
        case ('--lambda-max')
            call get_command_argument(i + 1, arg)
            read(arg, *) lmax
        case default
            write(error_unit, '(2a)') 'unknown option ', trim(arg)
            error stop 1
        end select
        i = i + 2
    end do
    call s97_read_panel(path, pn, ok, first, last)
    if (.not. ok) then
        write(error_unit, '(2a)') 'cannot read ', trim(path)
        error stop 1
    end if
    allocate(use(pn%m))
    use = .true.
    years = pn%t(pn%n) - pn%t(1)
    call split(models, mlist, nm)
    write(output_unit, '(3a,i0,5a,i0,a)') 'panel ', trim(path), ': ', pn%n, ' dates, ', pn%date(1), ' to ', &
        pn%date(pn%n), ', ', pn%m, ' contracts'
    write(output_unit, '(2a,l1)') 'short-term jump size: ', merge('Gaussian          ', 'double exponential', &
        xkind == ssj_gauss), '; delivery-month seasonal ', seasonal
    if (lmax > 0) then
        write(output_unit, '(a,f0.1,a)') 'jump intensities bounded by ', lmax, ' a year'
    else
        write(output_unit, '(a)') 'jump intensities unbounded'
    end if
    flush(output_unit)
    done = .false.
    ! the Gaussian model always (it starts the others)
    call fit_model('g')
    do k = 1, nm
        if (trim(mlist(k)) /= 'g') call fit_model(trim(mlist(k)))
    end do
    call compare()
    do k = 1, 6
        if (done(k) .and. k /= 1 .and. k /= 5) call jump_dates(k)
    end do
    if (len_trim(states_path) > 0) call write_states()

contains

    integer function model_index(code) result(ix)
        character(len=*), intent(in) :: code
        select case (code)
        case ('g')
            ix = 1
        case ('x')
            ix = 2
        case ('p')
            ix = 3
        case ('xp')
            ix = 4
        case ('r')
            ix = 5
        case ('rxp')
            ix = 6
        case default
            write(error_unit, '(2a)') 'unknown model ', code
            error stop 1
        end select
    end function model_index

    character(len=4) function model_code(ix)
        integer, intent(in) :: ix
        character(len=4), parameter :: codes(6) = ['g   ', 'x   ', 'p   ', 'xp  ', 'r   ', 'rxp ']
        model_code = codes(ix)
    end function model_code

    subroutine split(s, out, n)
        character(len=*), intent(in) :: s
        character(len=4), intent(out) :: out(:)
        integer, intent(out) :: n
        integer :: a, b
        n = 0
        a = 1
        do
            b = index(s(a:), ',')
            n = n + 1
            if (b == 0) then
                out(n) = s(a:len_trim(s))
                exit
            end if
            out(n) = s(a:a + b - 2)
            a = a + b
        end do
    end subroutine split

    function template(code) result(p)
        character(len=*), intent(in) :: code
        type(ssj_params) :: p
        p%seasonal = seasonal
        p%lmax = lmax
        if (seasonal) p%months = ssj_months(pn)
        allocate(p%me(pn%m))
        p%me = 0.005_dp
        select case (code)
        case ('x')
            p%xjump = xkind
        case ('p')
            p%pjump = ssj_gauss
        case ('xp')
            p%xjump = xkind
            p%pjump = ssj_gauss
        case ('r')
            p%nreg = 2
        case ('rxp')
            p%nreg = 2
            p%xjump = xkind
            p%pjump = ssj_gauss
        end select
    end function template

    ! carry the shared parameters of a fitted model into a template
    function carry(t, f) result(p)
        type(ssj_params), intent(in) :: t, f
        type(ssj_params) :: p
        p = t
        p%k = f%k
        p%sx = f%sx
        p%sp = f%sp
        p%rho = f%rho
        p%eta = f%eta
        p%phi = f%phi
        p%mus = f%mus
        p%seas = f%seas
        p%me = f%me
        if (t%xjump == f%xjump .and. f%xjump /= ssj_none) then
            p%lx = f%lx
            p%mx = f%mx
            p%hx = f%hx
            p%psi = f%psi
            p%alpha = f%alpha
        end if
        if (t%pjump == f%pjump .and. f%pjump /= ssj_none) then
            p%lp = f%lp
            p%mp = f%mp
            p%hp = f%hp
        end if
        if (t%nreg == 2 .and. f%nreg == 2) then
            p%s = f%s
            p%p11 = f%p11
            p%p22 = f%p22
        end if
    end function carry

    ! jump and regime starting values from a Gaussian fit
    function seeded(t, g) result(p)
        type(ssj_params), intent(in) :: t, g
        type(ssj_params) :: p
        real(dp) :: dx, dp_
        p = carry(t, g)
        dx = g%sx/sqrt(252.0_dp)
        dp_ = g%sp/sqrt(252.0_dp)
        p%sx = 0.8_dp*g%sx
        p%sp = 0.8_dp*g%sp
        p%lx = 10
        p%mx = 0
        p%hx = 5*dx
        p%psi = 0.5_dp
        p%alpha = max(1/(5*dx), 2.0_dp)
        p%lp = 10
        p%mp = 0
        p%hp = 5*dp_
        p%s = 2.5_dp
        p%p11 = 0.98_dp
        p%p22 = 0.9_dp
    end function seeded

    subroutine fit_model(code)
        character(len=*), intent(in) :: code
        type(ssj_params), allocatable :: st(:)
        type(ssj_params) :: t
        integer :: ix, j
        real(dp) :: kap(3) = [0.5_dp, 1.5_dp, 4.0_dp]

        ix = model_index(code)
        if (done(ix)) return
        t = template(code)
        select case (code)
        case ('g')
            allocate(st(3))
            do j = 1, 3
                st(j) = t
                st(j)%k = kap(j)
            end do
        case ('xp')
            allocate(st(1))
            st(1) = seeded(t, fits(1)%p)
            if (done(2) .and. done(3)) then
                st = [st, carry(carry(t, fits(3)%p), fits(2)%p)]
                st(2)%sp = fits(3)%p%sp
            end if
        case ('rxp')
            allocate(st(1))
            st(1) = seeded(t, fits(1)%p)
            if (done(4)) st = [st, carry(seeded(t, fits(1)%p), fits(4)%p)]
            if (done(5)) then
                st = [st, carry(seeded(t, fits(1)%p), fits(5)%p)]
                if (done(4)) then
                    st(size(st))%lx = fits(4)%p%lx
                    st(size(st))%hx = fits(4)%p%hx
                    st(size(st))%mx = fits(4)%p%mx
                    st(size(st))%psi = fits(4)%p%psi
                    st(size(st))%alpha = fits(4)%p%alpha
                    st(size(st))%lp = fits(4)%p%lp
                    st(size(st))%hp = fits(4)%p%hp
                    st(size(st))%mp = fits(4)%p%mp
                end if
            end if
        case default
            allocate(st(1))
            st(1) = seeded(t, fits(1)%p)
        end select
        call ssj_fit(pn, st, use, fits(ix), no_se=no_se)
        done(ix) = .true.
        call print_fit(ix)
    end subroutine fit_model

    subroutine print_fit(ix)
        integer, intent(in) :: ix
        integer :: j, np
        np = size(fits(ix)%value)
        write(output_unit, '(/,3a,f14.2,a,i0,a,i0,a,l1)') 'model ', trim(model_code(ix)), ': log-likelihood', &
            fits(ix)%loglik, ', parameters ', np, ', iterations ', fits(ix)%iterations, ', converged ', &
            fits(ix)%converged
        write(output_unit, '(a)') '   parameter    estimate     s.e.'
        do j = 1, np
            if (fits(ix)%names(j)(1:3) == 'me_') cycle
            write(output_unit, '(3x,a8,2f12.5)') fits(ix)%names(j), fits(ix)%value(j), fits(ix)%se(j)
        end do
        write(output_unit, '(a)', advance='no') '   measurement s.d. by contract:'
        do j = 1, pn%m
            write(output_unit, '(f8.4)', advance='no') fits(ix)%p%me(j)
        end do
        write(output_unit, '(a)') ''
        write(output_unit, '(a,f7.2,a)') '   half-life of the short-term factor', log(2.0_dp)/fits(ix)%p%k*12, ' months'
        flush(output_unit)
    end subroutine print_fit

    subroutine compare()
        integer :: ix, np, n
        real(dp) :: lr
        n = count(.not. ieee_is_nan(pn%y(2:, :)))
        write(output_unit, '(/,a)') 'comparison (LR against g; AIC and BIC on all prices)'
        write(output_unit, '(a)') '   model   log-lik   param      LR vs g        AIC          BIC'
        do ix = 1, 6
            if (.not. done(ix)) cycle
            np = size(fits(ix)%value)
            lr = 2*(fits(ix)%loglik - fits(1)%loglik)
            write(output_unit, '(3x,a4,f12.2,i6,f12.2,2f13.2)') model_code(ix), fits(ix)%loglik, np, lr, &
                -2*fits(ix)%loglik + 2*np, -2*fits(ix)%loglik + np*log(real(n, dp))
        end do
        write(output_unit, '(a)') '   Vuong z (per-date log-likelihoods; > 0 favours the first model)'
        call vuong(4, 5)
        call vuong(2, 3)
        call vuong(6, 4)
        call vuong(6, 5)
    end subroutine compare

    subroutine vuong(i1, i2)
        integer, intent(in) :: i1, i2
        real(dp), allocatable :: d(:)
        real(dp) :: m, s
        integer :: n
        if (.not. (done(i1) .and. done(i2))) return
        d = fits(i1)%lldate(2:) - fits(i2)%lldate(2:)
        n = size(d)
        m = sum(d)/n
        s = sqrt(sum((d - m)**2)/(n - 1))
        write(output_unit, '(3x,a4,a,a4,a,f10.2,a,f7.2)') model_code(i1), ' vs ', model_code(i2), ': difference', &
            sum(d), ', z', sqrt(real(n, dp))*m/s
    end subroutine vuong

    subroutine jump_dates(ix)
        integer, intent(in) :: ix
        real(dp) :: ll(pn%n), jx(pn%n), jp(pn%n), pr(pn%n), st(2, pn%n)
        logical :: good, taken(pn%n)
        integer :: f, j, i, jl
        type(ssj_params) :: p

        p = fits(ix)%p
        call ssj_filter(p, pn, use, ll, good, jx=jx, jp=jp, preg=pr, state=st)
        write(output_unit, '(/,3a)') 'model ', trim(model_code(ix)), ': jumps'
        if (p%xjump /= ssj_none) write(output_unit, '(a,f7.2,a,f7.2,a,i0,a,f7.2)') &
            '   short-term: intensity', p%lx, ' a year; expected in sample', sum(jx)/years, &
            ' a year; dates with probability > 0.5: ', count(jx > 0.5_dp), '; jump s.d.', jump_sd(p, 1)
        if (p%pjump /= ssj_none) write(output_unit, '(a,f7.2,a,f7.2,a,i0,a,f7.2)') &
            '   long-term:  intensity', p%lp, ' a year; expected in sample', sum(jp)/years, &
            ' a year; dates with probability > 0.5: ', count(jp > 0.5_dp), '; jump s.d.', jump_sd(p, 2)
        if (p%nreg == 2) write(output_unit, '(a,f7.3,a,f6.2,a)') '   share of dates in the high-volatility regime', &
            sum(pr)/pn%n, ' (volatility x', p%s, ')'
        jl = pn%m
        do f = 1, 2
            if (f == 1 .and. p%xjump == ssj_none) cycle
            if (f == 2 .and. p%pjump == ssj_none) cycle
            write(output_unit, '(3a)') '   largest posterior probabilities of a ', merge('short-term', 'long-term ', &
                f == 1), ' jump:'
            write(output_unit, '(a)') '     date         prob   dlnF first   dlnF last       dx        dp'
            taken = .false.
            do j = 1, min(ntop, pn%n - 1)
                if (f == 1) then
                    i = maxloc(jx, 1, .not. taken)
                else
                    i = maxloc(jp, 1, .not. taken)
                end if
                taken(i) = .true.
                if (i < 2) cycle
                write(output_unit, '(5x,a10,f8.3,4f11.4)') pn%date(i), merge(jx(i), jp(i), f == 1), &
                    pn%y(i, 1) - pn%y(i - 1, 1), pn%y(i, jl) - pn%y(i - 1, jl), st(1, i) - st(1, i - 1), &
                    st(2, i) - st(2, i - 1)
            end do
        end do
        flush(output_unit)
    end subroutine jump_dates

    real(dp) function jump_sd(p, f) result(s)
        type(ssj_params), intent(in) :: p
        integer, intent(in) :: f
        if (f == 1) then
            if (p%xjump == ssj_gauss) then
                s = sqrt(p%hx**2 + p%mx**2)
            else
                s = sqrt(2.0_dp)/p%alpha
            end if
        else
            s = sqrt(p%hp**2 + p%mp**2)
        end if
    end function jump_sd

    subroutine write_states()
        real(dp) :: ll(pn%n), jx(pn%n), jp(pn%n), pr(pn%n), st(2, pn%n)
        logical :: good
        integer :: u, i, ix
        ix = 0
        do i = 6, 1, -1
            if (done(i)) then
                ix = i
                exit
            end if
        end do
        call ssj_filter(fits(ix)%p, pn, use, ll, good, jx=jx, jp=jp, preg=pr, state=st)
        open(newunit=u, file=trim(states_path), status='replace', action='write')
        write(u, '(a)') 'date,x,p,prob_x_jump,prob_p_jump,prob_high_vol'
        do i = 1, pn%n
            write(u, '(a,",",es14.6,",",es14.6,3(",",f8.5))') pn%date(i), st(:, i), jx(i), jp(i), pr(i)
        end do
        close(u)
    end subroutine write_states

end program commodity_ss_jump
