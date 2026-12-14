program vix
    use iso_fortran_env, only: input_unit, output_unit
    use qf_equity, only: dp
    use qf_vix, only: vix_term_result, vix_index_result, vix_term, vix_constant_maturity, vix_years
    implicit none
    type(vix_term_result) :: term(2)
    type(vix_index_result) :: cm
    real(dp) :: cm_minutes, minutes(2), rate
    real(dp), allocatable :: k(:), cb(:), ca(:), pb(:), pa(:)
    character(len=4), parameter :: names(2) = ['near', 'next']
    character(len=*), parameter :: fmt = '(a,",",i0,",",i0,4(",",es24.16e3),2(",",i0),4(",",es24.16e3))'
    integer :: i, j, n, io

    read(input_unit, *, iostat=io) cm_minutes
    if (io /= 0) error stop 'expected constant-maturity minutes'
    write(output_unit, '(a)') 'term,status,minutes,forward,atm_strike,k0,strip_sum,n_put,n_call,' // &
        'forward_correction,variance,index,years'
    do i = 1, 2
        read(input_unit, *, iostat=io) minutes(i), rate, n
        if (io /= 0) error stop 'expected a term header: minutes rate nstrikes'
        if (n < 3 .or. n > 100000) error stop 'invalid strike count'
        allocate(k(n), cb(n), ca(n), pb(n), pa(n))
        do j = 1, n
            read(input_unit, *, iostat=io) k(j), cb(j), ca(j), pb(j), pa(j)
            if (io /= 0) error stop 'expected strike call_bid call_ask put_bid put_ask'
        end do
        term(i) = vix_term(vix_years(minutes(i)), rate, k, cb, ca, pb, pa)
        write(output_unit, fmt) names(i), term(i)%status, int(minutes(i)), term(i)%forward, term(i)%atm_strike, &
            term(i)%k0, term(i)%strip_sum, term(i)%n_put, term(i)%n_call, term(i)%forward_correction, &
            term(i)%variance, term(i)%index, vix_years(minutes(i))
        deallocate(k, cb, ca, pb, pa)
    end do
    cm = vix_constant_maturity(vix_years(minutes(1)), term(1)%variance, vix_years(minutes(2)), term(2)%variance, &
        vix_years(cm_minutes))
    write(output_unit, '(a,",",i0,",",i0,",,,,,,,,",es24.16e3,",",es24.16e3,",",es24.16e3)') &
        'constant', cm%status, int(cm_minutes), cm%variance, cm%index, vix_years(cm_minutes)
end program vix
