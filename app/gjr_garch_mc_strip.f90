program gjr_garch_mc_strip_cli
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put
    use qf_gjr_garch, only: gjr_garch_parameters
    use qf_gjr_garch_mc, only: gjr_garch_mc_result,gjr_garch_mc_strip
    implicit none
    type(gjr_garch_parameters) :: model
    type(gjr_garch_mc_result), allocatable :: out(:)
    integer, allocatable :: sides(:)
    real(dp), allocatable :: strikes(:)
    character(len=1024) :: path
    character :: side
    integer :: u,ios,n,steps,i
    integer :: pairs
    integer(int64) :: seed
    real(dp) :: spot,df,yield_df
    if (command_argument_count()/=1) error stop 'usage: gjr_garch_mc_strip STRIP_FILE'
    call get_command_argument(1,path)
    open(newunit=u,file=trim(path),action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'cannot open strip file'
    read(u,*,iostat=ios) n,steps,spot,df,yield_df,pairs,seed
    if (ios/=0) error stop 'expected N STEPS SPOT DISCOUNT YIELD_DISCOUNT PAIRS SEED'
    if (n<1.or.n>100000) error stop 'invalid strike count'
    read(u,*,iostat=ios) model%initial_variance,model%omega,model%alpha,model%beta,model%gamma,model%lambda
    if (ios/=0) error stop 'expected INITIAL_VARIANCE OMEGA ALPHA BETA GAMMA LAMBDA'
    allocate(sides(n),strikes(n))
    do i=1,n
        read(u,*,iostat=ios) side,strikes(i)
        if (ios/=0) error stop 'expected C or P followed by strike'
        select case(side)
        case('C','c'); sides(i)=qf_call
        case('P','p'); sides(i)=qf_put
        case default; error stop 'side must be C or P'
        end select
    end do
    close(u)
    out=gjr_garch_mc_strip(sides,spot,strikes,df,yield_df,steps,model,pairs,seed)
    print '(a)', 'price,standard_error,pairs,status'
    do i=1,n
        print '(es25.16,a,es25.16,a,i0,a,i0)',out(i)%price,',',out(i)%standard_error,',', &
            out(i)%pairs,',',out(i)%status
    end do
end program gjr_garch_mc_strip_cli
