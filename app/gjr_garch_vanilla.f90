program gjr_garch_vanilla
    use qf_equity, only: dp,qf_call,qf_put
    use qf_gjr_garch, only: gjr_garch_parameters,gjr_garch_result,gjr_garch_strip
    implicit none
    type(gjr_garch_parameters) :: model
    type(gjr_garch_result), allocatable :: out(:)
    integer, allocatable :: sides(:)
    real(dp), allocatable :: strikes(:)
    character(len=1024) :: path
    character :: side
    integer :: u,ios,n,steps,i
    real(dp) :: spot,df,yield_df
    if (command_argument_count()/=1) error stop 'usage: gjr_garch_vanilla STRIP_FILE'
    call get_command_argument(1,path)
    open(newunit=u,file=trim(path),action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'cannot open strip file'
    read(u,*,iostat=ios) n,steps,spot,df,yield_df
    if (ios/=0) error stop 'expected N STEPS SPOT DISCOUNT YIELD_DISCOUNT'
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
    out=gjr_garch_strip(sides,spot,strikes,df,yield_df,steps,model)
    print '(a)', 'price,status,violates_bounds'
    do i=1,n
        print '(es25.16,a,i0,a,l1)',out(i)%price,',',out(i)%status,',',out(i)%violates_bounds
    end do
end program gjr_garch_vanilla
