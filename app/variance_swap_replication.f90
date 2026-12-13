program variance_swap_replication
    use iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp
    use qf_variance_swap, only: variance_swap_result, replicate_variance_swap, replicate_variance_swap_ql, variance_swap_pv
    implicit none
    type(variance_swap_result) :: native, ql
    real(dp) :: spot, forward, discount, maturity, dk, strike_var, notional
    real(dp), allocatable :: ps(:), pp(:), cs(:), cp(:)
    integer :: np, nc, i, j, n, io

    read(input_unit, *, iostat=io) n
    if (io /= 0) error stop 'expected case count'
    if (n < 1 .or. n > 100000) error stop 'invalid case count'
    write(output_unit, '(a)') 'case,status,variance,put_contribution,call_contribution,carry_correction,pv,' // &
        'ql_status,ql_variance,ql_pv'
    do i = 1, n
        read(input_unit, *, iostat=io) spot, forward, discount, maturity, dk, strike_var, notional, np, nc
        if (io /= 0) error stop 'expected a case header'
        if (min(np,nc) < 1 .or. max(np,nc) > 100000) error stop 'invalid strip length'
        allocate(ps(np), pp(np), cs(nc), cp(nc))
        do j = 1, np
            read(input_unit, *, iostat=io) ps(j), pp(j)
            if (io /= 0) error stop 'expected put strike and discounted premium'
        end do
        do j = 1, nc
            read(input_unit, *, iostat=io) cs(j), cp(j)
            if (io /= 0) error stop 'expected call strike and discounted premium'
        end do
        native = replicate_variance_swap(forward, discount, maturity, dk, ps, pp, cs, cp)
        ql = replicate_variance_swap_ql(spot, discount, maturity, dk, ps, pp, cs, cp)
        write(output_unit, '(i0,",",i0,5(",",es24.16e3),",",i0,2(",",es24.16e3))') &
            i, native%status, native%variance, native%put_contribution, native%call_contribution, &
            native%carry_correction, variance_swap_pv(native%variance, strike_var, notional, discount), &
            ql%status, ql%variance, variance_swap_pv(ql%variance, strike_var, notional, discount)
        deallocate(ps, pp, cs, cp)
    end do
end program variance_swap_replication
