! How the volatility of VIX moves with its level, from daily history.
!   vix_elasticity indices.csv [column]
! indices.csv has a Date column (YYYY-MM-DD) and the column (default VIX);
! rows with a missing value are skipped. With v = (VIX/100)^2:
!   bucket   realized volatility of daily log VIX changes by VIX level at the
!            start of the day, and the mean VVIX there when a VVIX column exists;
!   cev      quasi-maximum-likelihood fit of dv = kappa(theta - v)dt +
!            sigma v^gamma dW (qf_cev_elasticity) with a 95% interval for
!            gamma, on the whole sample and on 1990-2007, 2008-2019, 2020-.
! gamma = 1/2 is Heston, 1 lognormal (Hull-White, Bergomi), 3/2 the 3/2 model.
program vix_elasticity
    use iso_fortran_env, only: output_unit
    use qf_equity, only: dp
    use qf_cev_elasticity, only: cev_fit_result, cev_fit
    implicit none
    character(len=4096) :: line
    character(len=64) :: column, fields(64)
    character(len=10), allocatable :: date(:)
    real(dp), allocatable :: vix(:), vvix(:)
    real(dp), parameter :: edges(8) = [0.0_dp, 13.0_dp, 16.0_dp, 20.0_dp, 25.0_dp, 30.0_dp, 40.0_dp, 1000.0_dp]
    character(len=1024) :: file
    integer :: u, io, nf, cd, cv, cvv, n, i
    real(dp) :: x, y

    if (command_argument_count() < 1) error stop 'usage: vix_elasticity indices.csv [column]'
    call get_command_argument(1, file)
    column = 'VIX'
    if (command_argument_count() >= 2) call get_command_argument(2, column)
    open(newunit=u, file=trim(file), status='old', action='read', iostat=io)
    if (io /= 0) error stop 'cannot open the indices file'
    read(u, '(a)', iostat=io) line
    call split(line, fields, nf)
    cd = 0
    cv = 0
    cvv = 0
    do i = 1, nf
        if (fields(i) == 'Date') cd = i
        if (fields(i) == column) cv = i
        if (fields(i) == 'VVIX') cvv = i
    end do
    if (cd == 0 .or. cv == 0) error stop 'the file needs Date and the chosen column'
    allocate(date(20000), vix(20000), vvix(20000))
    n = 0
    do
        read(u, '(a)', iostat=io) line
        if (io /= 0) exit
        call split(line, fields, nf)
        if (nf < cv) cycle
        read(fields(cv), *, iostat=io) x
        if (io /= 0 .or. .not. (x > 0) .or. len_trim(fields(cv)) == 0) cycle
        y = -1
        if (cvv > 0 .and. nf >= cvv) then
            if (len_trim(fields(cvv)) > 0) read(fields(cvv), *, iostat=io) y
            if (io /= 0) y = -1
        end if
        n = n + 1
        if (n > size(vix)) error stop 'at most 20000 rows'
        date(n) = fields(cd)(1:10)
        vix(n) = x
        vvix(n) = y
    end do
    close(u)
    write(output_unit, '(a,i0,a,a,a,a)') 'rows ', n, ', ', date(1), ' to ', date(n)
    call buckets()
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') 'cev,period,days,gamma,gamma_lo,gamma_hi,kappa,theta_vol,sigma,vol_log_vix_ratio_40_over_15'
    call fit_period('all', '0000', '9999')
    call fit_period('1990-2007', '1990', '2007')
    call fit_period('2008-2019', '2008', '2019')
    call fit_period('2020-', '2020', '9999')
contains
    subroutine buckets()
        real(dp) :: s(7), c(7), sv(7), cvn(7), r
        integer :: b

        s = 0
        c = 0
        sv = 0
        cvn = 0
        do i = 1, n - 1
            r = log(vix(i+1)/vix(i))
            do b = 1, 7
                if (vix(i) >= edges(b) .and. vix(i) < edges(b+1)) then
                    s(b) = s(b) + r*r
                    c(b) = c(b) + 1
                    if (vvix(i) > 0) then
                        sv(b) = sv(b) + vvix(i)
                        cvn(b) = cvn(b) + 1
                    end if
                end if
            end do
        end do
        write(output_unit, '(a)') 'bucket,vix_lo,vix_hi,days,vol_log_vix,mean_vvix'
        do b = 1, 7
            if (c(b) < 2) cycle
            write(output_unit, '(a,2(",",f0.1),",",i0,",",f0.4,",",f0.2)') 'bucket', edges(b), &
                min(edges(b+1), 999.0_dp), nint(c(b)), sqrt(252*s(b)/c(b)), merge(sv(b)/max(cvn(b), 1.0_dp), &
                -1.0_dp, cvn(b) > 0)
        end do
    end subroutine buckets

    ! A fit on the rows whose year lies in [y0, y1].
    subroutine fit_period(name, y0, y1)
        character(*), intent(in) :: name, y0, y1
        type(cev_fit_result) :: f
        real(dp), allocatable :: v(:)
        integer :: i0, i1

        i0 = 0
        i1 = 0
        do i = 1, n
            if (date(i)(1:4) >= y0 .and. date(i)(1:4) <= y1) then
                if (i0 == 0) i0 = i
                i1 = i
            end if
        end do
        if (i0 == 0 .or. i1 - i0 < 20) return
        v = (vix(i0:i1)/100)**2
        f = cev_fit(v, 1.0_dp/252)
        write(output_unit, '(a,",",a,",",i0,7(",",f0.4))') 'cev', name, f%n, f%gamma, f%gamma_lo, f%gamma_hi, &
            f%kappa, 100*sqrt(max(f%theta, 0.0_dp)), f%sigma, (40.0_dp/15)**(2*f%gamma - 2)
    end subroutine fit_period

    subroutine split(text, out, count)
        character(*), intent(in) :: text
        character(len=64), intent(out) :: out(:)
        integer, intent(out) :: count
        integer :: p, q, l

        count = 0
        out = ''
        p = 1
        l = len_trim(text)
        if (l > 0) then
            if (text(l:l) == achar(13)) l = len_trim(text(:l-1))      ! CRLF files
        end if
        do while (p <= l + 1 .and. count < size(out))
            q = index(text(p:l), ',')
            count = count + 1
            if (q == 0) then
                out(count) = adjustl(text(p:l))
                exit
            end if
            out(count) = adjustl(text(p:p+q-2))
            p = p + q
        end do
    end subroutine split
end program vix_elasticity
