program dupire_roundtrip
    use qf_equity, only: qf_ok
    use qf_dupire_roundtrip, only: dupire_roundtrip_report,dupire_mixture_roundtrip
    use qf_dupire, only: dupire_status_name
    use qf_fd, only: fd_invalid_local_vol,fd_bad_grid,fd_no_convergence,fd_status_name
    implicit none
    type(dupire_roundtrip_report) :: result
    integer :: i
    character(:), allocatable :: label

    result=dupire_mixture_roundtrip()
    select case(result%status)
    case(qf_ok)
    case(fd_invalid_local_vol,fd_bad_grid,fd_no_convergence)
        label=fd_status_name(result%status)
        error stop label
    case default
        label=dupire_status_name(result%status)
        error stop label
    end select
    print '(a)', 'side,expiry,strike,exact,p180,p540,p1080'
    do i=1,size(result%rows)
        associate(row=>result%rows(i))
            print '(i0,6(a,f15.8))', row%side,',',row%expiry,',',row%strike,',',row%reference, &
                ',',row%price(1),',',row%price(2),',',row%price(3)
        end associate
    end do
    print '(a,3es14.5)', 'Maximum price errors: ', result%max_error
    print '(a,3es14.5)', 'Maximum put-call parity errors: ', result%max_parity_error
    print '(a,es14.5)', 'Maximum price error with coarser coefficient table: ', result%max_coarse_table_error
    print '(a,es14.5)', 'Maximum tabulated volatility error: ', result%max_coefficient_gap
end program dupire_roundtrip
