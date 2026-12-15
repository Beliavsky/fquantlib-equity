! Model-free SPX / VIX consistency report, and VVIX. Reads the vix_joint_fit
! input format (spx, vix_futures and vix_options sections; any later lines
! are ignored except one optional model line):
!   model heston v0 kappa theta sigma rho
!   model svvj   v0 kappa theta sigma rho lambda eta
!   model svcj   v0 kappa theta sigma rho lambda eta mu_j rho_j delta_j
! SPX: each slice's VIX-style term variance (vix_term), with the side not
! quoted at a strike filled by put-call parity from spot, rate and dividend
! yield. VIX: for each option expiry, the Jensen bound, the replicated future,
! the convexity gap and the strip's VVIX term variance (qf_vix_consistency).
! A strike quoted on one side only is filled by parity on the quoted future,
! so the parity check then holds by construction. With a model line the same
! report is computed for the model on the same strikes, with its exact
! forward variance and future.
program vix_consistency_app
    use iso_fortran_env, only: input_unit, output_unit
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_is_finite
    use qf_equity, only: dp, qf_call, qf_put, qf_ok
    use qf_vix, only: vix_term_result, vix_term, vix_index_result, vix_term_30d
    use qf_vix_consistency, only: vix_consistency_result, vix_consistency, spx_forward_variance, vvix_index
    use qf_svvj, only: svvj_parameters, svvj_vix_future_result, svvj_vix_future, svvj_vix_option_result, &
        svvj_vix_option_strip
    implicit none
    type :: slice
        real(dp) :: spot = 0, maturity = 0, rate = 0, dividend_yield = 0, futures = 0
        integer, allocatable :: side(:)
        real(dp), allocatable :: strike(:), price(:)
    end type slice
    type(slice), allocatable :: spx(:), vix(:)
    real(dp), allocatable :: fut_t(:), fut_p(:), term_t(:), term_v(:)
    type(vix_consistency_result), allocatable :: mkt(:), mdl(:)
    type(svvj_parameters) :: model
    logical :: have_model
    character(len=2000) :: line
    character(len=16) :: word, kind
    real(dp) :: values(10)
    integer :: n, i, io

    call read_section('spx', spx, .true.)
    call header('vix_futures', n)
    allocate(fut_t(n), fut_p(n))
    do i = 1, n
        read(input_unit, *, iostat=io) fut_t(i), fut_p(i)
        if (io /= 0) error stop 'expected: maturity price'
    end do
    call read_section('vix_options', vix, .false.)
    have_model = .false.
    do
        read(input_unit, '(a)', iostat=io) line
        if (io /= 0) exit
        read(line, *, iostat=io) word
        if (io /= 0 .or. word /= 'model') cycle
        values = 0
        read(line, *, iostat=io) word, kind
        select case (kind)
        case ('heston')
            read(line, *, iostat=io) word, kind, values(1:5)
        case ('svvj')
            read(line, *, iostat=io) word, kind, values(1:7)
        case ('svcj')
            read(line, *, iostat=io) word, kind, values(1:10)
        case default
            error stop 'model kind: heston, svvj or svcj'
        end select
        if (io /= 0) error stop 'expected: model kind and its parameters'
        model = svvj_parameters(values(1), values(2), values(3), values(4), values(5), values(6), values(7), &
            values(8), values(9), values(10))
        have_model = .true.
    end do

    call spx_terms()
    call market_report()
    if (have_model) call model_report()
    call write_report()
contains
    subroutine header(name, count)
        character(*), intent(in) :: name
        integer, intent(out) :: count

        read(input_unit, *, iostat=io) word, count
        if (io /= 0 .or. word /= name .or. count < 0 .or. count > 10000) error stop 'expected a section header'
    end subroutine header

    subroutine read_section(name, s, is_spx)
        character(*), intent(in) :: name
        type(slice), allocatable, intent(out) :: s(:)
        logical, intent(in) :: is_spx
        integer :: m, j, cnt

        call header(name, cnt)
        allocate(s(cnt))
        do i = 1, cnt
            if (is_spx) then
                read(input_unit, *, iostat=io) s(i)%spot, s(i)%maturity, s(i)%rate, s(i)%dividend_yield, m
            else
                read(input_unit, *, iostat=io) s(i)%maturity, s(i)%rate, s(i)%futures, m
            end if
            if (io /= 0 .or. m < 1 .or. m > 100000) error stop 'expected a slice header'
            allocate(s(i)%side(m), s(i)%strike(m), s(i)%price(m))
            do j = 1, m
                read(input_unit, *, iostat=io) s(i)%side(j), s(i)%strike(j), s(i)%price(j)
                if (io /= 0) error stop 'expected: side strike premium'
            end do
        end do
    end subroutine read_section

    ! Calls and puts on the distinct strikes of a slice: quoted sides as given,
    ! the other side by parity with forward fwd and discount factor df.
    subroutine both_sides(s, fwd, df, k, c, p)
        type(slice), intent(in) :: s
        real(dp), intent(in) :: fwd, df
        real(dp), allocatable, intent(out) :: k(:), c(:), p(:)
        real(dp), allocatable :: ks(:)
        integer :: j, m, nk, idx
        logical, allocatable :: hc(:), hp(:)

        m = size(s%strike)
        allocate(ks(m))
        nk = 0
        do j = 1, m
            if (nk > 0) then
                if (any(ks(1:nk) == s%strike(j))) cycle
            end if
            nk = nk + 1
            ks(nk) = s%strike(j)
        end do
        k = sort(ks(1:nk))
        allocate(c(nk), p(nk), hc(nk), hp(nk))
        hc = .false.
        hp = .false.
        do j = 1, m
            idx = findloc(k, s%strike(j), 1)
            if (s%side(j) == qf_call) then
                c(idx) = s%price(j)
                hc(idx) = .true.
            else
                p(idx) = s%price(j)
                hp(idx) = .true.
            end if
        end do
        where (.not. hc) c = p + df*(fwd - k)
        where (.not. hp) p = c - df*(fwd - k)
        c = max(c, 0.0_dp)
        p = max(p, 0.0_dp)
    end subroutine both_sides

    pure function sort(a) result(b)
        real(dp), intent(in) :: a(:)
        real(dp) :: b(size(a)), t
        integer :: i2, j2

        b = a
        do i2 = 2, size(b)
            t = b(i2)
            j2 = i2 - 1
            do while (j2 >= 1)
                if (b(j2) <= t) exit
                b(j2+1) = b(j2)
                j2 = j2 - 1
            end do
            b(j2+1) = t
        end do
    end function sort

    subroutine spx_terms()
        type(vix_term_result) :: tr
        real(dp), allocatable :: k(:), c(:), p(:)
        real(dp) :: fwd, df

        allocate(term_t(size(spx)), term_v(size(spx)))
        write(output_unit, '(a)') 'spx_term,maturity,strikes,forward,variance,index,status'
        do i = 1, size(spx)
            fwd = spx(i)%spot*exp((spx(i)%rate - spx(i)%dividend_yield)*spx(i)%maturity)
            df = exp(-spx(i)%rate*spx(i)%maturity)
            call both_sides(spx(i), fwd, df, k, c, p)
            tr = vix_term(spx(i)%maturity, spx(i)%rate, k, c, c, p, p)
            term_t(i) = spx(i)%maturity
            term_v(i) = tr%variance
            write(output_unit, '(a,",",es15.7e3,",",i0,3(",",es15.7e3),",",i0)') 'spx', spx(i)%maturity, size(k), &
                tr%forward, tr%variance, tr%index, tr%status
        end do
        write(output_unit, '(a)') ''
        ! Interpolation needs increasing maturities.
        call sort_terms()
    end subroutine spx_terms

    subroutine sort_terms()
        integer :: a, b
        real(dp) :: t

        do a = 2, size(term_t)
            do b = a, 2, -1
                if (term_t(b-1) <= term_t(b)) exit
                t = term_t(b); term_t(b) = term_t(b-1); term_t(b-1) = t
                t = term_v(b); term_v(b) = term_v(b-1); term_v(b-1) = t
            end do
        end do
    end subroutine sort_terms

    subroutine market_report()
        real(dp), allocatable :: k(:), c(:), p(:)
        real(dp) :: fv, quoted
        integer :: st, j

        allocate(mkt(size(vix)))
        do i = 1, size(vix)
            call both_sides(vix(i), vix(i)%futures, exp(-vix(i)%rate*vix(i)%maturity), k, c, p)
            quoted = vix(i)%futures
            do j = 1, size(fut_t)
                if (fut_t(j) == vix(i)%maturity) quoted = fut_p(j)
            end do
            call spx_forward_variance(term_t, term_v, vix(i)%maturity, fv, st)
            mkt(i) = vix_consistency(fv, vix(i)%maturity, vix(i)%rate, quoted, k, c, p)
            if (st /= qf_ok) mkt(i)%status = st
        end do
    end subroutine market_report

    subroutine model_report()
        real(dp), allocatable :: k(:), c(:), p(:)
        type(svvj_vix_future_result) :: f
        type(svvj_vix_option_result), allocatable :: oc(:), op(:)

        allocate(mdl(size(vix)))
        do i = 1, size(vix)
            call both_sides(vix(i), vix(i)%futures, exp(-vix(i)%rate*vix(i)%maturity), k, c, p)
            f = svvj_vix_future(model, vix(i)%maturity)
            allocate(oc(size(k)), op(size(k)))
            call svvj_vix_option_strip([(qf_call, io = 1, size(k))], model, k, vix(i)%maturity, vix(i)%rate, oc)
            call svvj_vix_option_strip([(qf_put, io = 1, size(k))], model, k, vix(i)%maturity, vix(i)%rate, op)
            c = oc%price
            p = op%price
            mdl(i) = vix_consistency(f%expected_square/1.0e4_dp, vix(i)%maturity, vix(i)%rate, f%price, k, c, p)
            if (f%status /= qf_ok .or. any(oc%status /= qf_ok) .or. any(op%status /= qf_ok)) mdl(i)%status = 6
            deallocate(oc, op)
        end do
    end subroutine model_report

    subroutine write_report()
        type(vix_index_result) :: v30
        integer :: j

        write(output_unit, '(a)') 'source,maturity,quoted_future,parity_forward,replicated_future,upper_bound,' &
            //'spx_vix_variance,option_vix_variance,convexity_gap,vvix_term,violations,bound_violated,status'
        do i = 1, size(vix)
            call row('market', mkt(i))
            if (have_model) call row('model', mdl(i))
        end do
        ! 30-day VVIX from the two expiries around 30 days, if any.
        do j = 1, size(vix) - 1
            if (vix(j)%maturity <= vix_term_30d .and. vix(j+1)%maturity >= vix_term_30d) then
                write(output_unit, '(a)') ''
                write(output_unit, '(a)') 'vvix_30d,source,index'
                v30 = vvix_index(vix(j)%maturity, mkt(j)%vvix_variance, vix(j+1)%maturity, mkt(j+1)%vvix_variance)
                write(output_unit, '(a,",",es15.7e3)') 'vvix_30d,market', v30%index
                if (have_model) then
                    v30 = vvix_index(vix(j)%maturity, mdl(j)%vvix_variance, vix(j+1)%maturity, &
                        mdl(j+1)%vvix_variance)
                    write(output_unit, '(a,",",es15.7e3)') 'vvix_30d,model', v30%index
                end if
                exit
            end if
        end do
    end subroutine write_report

    subroutine row(name, r)
        character(*), intent(in) :: name
        type(vix_consistency_result), intent(in) :: r

        write(output_unit, '(a,9(",",es15.7e3),",",i0,",",l1,",",i0)') name, r%maturity, r%quoted, &
            r%parity_forward, r%replicated, r%upper_bound, r%spx_vix_variance, r%option_vix_variance, &
            r%convexity_gap, r%vvix, r%violations, r%bound_violated, r%status
    end subroutine row
end program vix_consistency_app
