program bates_mc_vanilla
    use, intrinsic :: iso_fortran_env, only: error_unit
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,status_name
    use qf_bates_mc, only: heston_mc_result,bates_european_mc,heston_parameters,bates_jumps
    use qf_mc_curve_cli, only: mc_curve_args,forward_path,read_mc_curve_flag,load_mc_curves
    implicit none
    character(4096) :: arg
    character(128) :: expiry_field
    type(mc_curve_args) :: curve_options
    type(forward_path), allocatable :: rate_path,yield_path
    logical :: handled
    integer :: side,i,ios,paths,steps,seed
    real(dp) :: x(13)
    type(heston_parameters) :: model
    type(heston_mc_result) :: out
    if (command_argument_count()<14) call usage()
    call get_command_argument(1,arg,status=ios)
    if (ios/=0) call usage()
    select case (arg)
    case ('C','c')
        side=qf_call
    case ('P','p')
        side=qf_put
    case default
        call usage()
    end select
    do i=1,size(x)
        call get_command_argument(i+1,arg,status=ios)
        if (ios/=0) call usage()
        if (i==3) then
            if (len_trim(arg)>len(expiry_field)) call usage()
            expiry_field=arg(:len(expiry_field))
            cycle
        end if
        if (.not. numeric_arg(arg)) call usage()
        read(arg,*,iostat=ios) x(i)
        if (ios/=0) call usage()
    end do
    paths=65536
    steps=64
    seed=42
    do i=15,command_argument_count()
        call get_command_argument(i,arg,status=ios)
        if (ios/=0) call usage()
        call read_mc_curve_flag(arg,curve_options,handled)
        if (handled) cycle
        if (index(arg,'--paths=')==1) then
            if (.not. numeric_arg(arg(9:))) call usage()
            read(arg(9:),*,iostat=ios) paths
        else if (index(arg,'--steps=')==1) then
            if (.not. numeric_arg(arg(9:))) call usage()
            read(arg(9:),*,iostat=ios) steps
        else if (index(arg,'--seed=')==1) then
            if (.not. numeric_arg(arg(8:))) call usage()
            read(arg(8:),*,iostat=ios) seed
        else
            call usage()
        end if
        if (ios/=0) call usage()
    end do
    call load_mc_curves(expiry_field,curve_options,x(3),rate_path,yield_path)
    model=heston_parameters(x(6),x(7),x(8),x(9),x(10))
    out=bates_european_mc(side,x(1),x(2),x(3),x(4),x(5),model,bates_jumps(x(11),x(12),x(13)), &
        paths,steps,seed,rate_path,yield_path)
    if (out%status/=qf_ok) then
        write(error_unit,'(a)') trim(status_name(out%status))
        error stop 'Bates Monte Carlo pricing failed'
    end if
    print '(a)', 'price,standard_error,ci95_lower,ci95_upper,normalized_spot_mean,normalized_spot_se,'// &
        'variance_mean,variance_se,variance_variance,mixed_mean,mixed_se,paths,steps,quadratic_steps,'// &
        'exponential_steps,zero_atoms,positive_payoffs'
    print '(11(es23.14e3,:,","),6(i0,:,","))',out%price,out%standard_error,out%ci_lower,out%ci_upper, &
        out%normalized_spot_mean,out%normalized_spot_se,out%variance_mean,out%variance_se,out%variance_variance, &
        out%mixed_mean,out%mixed_se,out%paths,out%steps,out%quadratic_steps,out%exponential_steps,out%zero_atoms, &
        out%positive_payoffs
contains
    pure elemental logical function numeric_arg(s) result(ok)
        character(*), intent(in) :: s
        ok=len_trim(s)>0 .and. verify(trim(s),'0123456789+-.eEdD')==0
    end function numeric_arg

    subroutine usage()
        write(error_unit,'(a)') 'Usage: bates_mc_vanilla C|P spot strike years|expiry r q v0 kappa theta sigma rho '// &
            'lambda log_mean log_sd '// &
            '[--paths=N] [--steps=N] [--seed=N]'
        write(error_unit,'(a)') '  [--valuation-date=YYYY-MM-DD] [--curve=FILE] [--dividend-curve=FILE]'
        write(error_unit,'(a)') '  [--extrapolate] [--dividend-extrapolate]'
        error stop 2
    end subroutine usage
end program bates_mc_vanilla
