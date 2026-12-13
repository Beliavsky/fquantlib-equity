program gjr_garch_bermudan_cli
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put
    use qf_gjr_garch, only: gjr_garch_parameters
    use qf_gjr_garch_mc, only: gjr_garch_bermudan_result,gjr_garch_bermudan_strip
    implicit none
    type(gjr_garch_parameters) :: model
    type(gjr_garch_bermudan_result), allocatable :: out(:)
    integer, allocatable :: sides(:)
    real(dp), allocatable :: strikes(:)
    character(len=1024) :: path
    character :: side
    integer :: u,ios,n,steps,i
    integer :: pairs,exercise_step,training_pairs
    integer(int64) :: seed
    real(dp) :: spot,df,yield_df
    if (command_argument_count()/=1) error stop 'usage: gjr_garch_bermudan STRIP_FILE'
    call get_command_argument(1,path)
    open(newunit=u,file=trim(path),action='read',status='old',iostat=ios)
    if (ios/=0) error stop 'cannot open strip file'
    read(u,*,iostat=ios) n,steps,exercise_step,spot,df,yield_df,pairs,seed,training_pairs
    if (ios/=0) error stop 'expected N STEPS EXERCISE_STEP SPOT DF YIELD_DF PAIRS SEED TRAINING_PAIRS'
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
    out=gjr_garch_bermudan_strip(sides,spot,strikes,df,yield_df,steps,exercise_step,model,pairs,seed,training_pairs)
    print '(a)', 'price,standard_error,european,premium,premium_se,exercise_fraction,pairs,training_pairs,fit_rank,status'
    do i=1,n
        print '(6(es25.16,a),3(i0,a),i0)',out(i)%price,',',out(i)%standard_error,',',out(i)%european,',', &
            out(i)%premium,',',out(i)%premium_se,',',out(i)%early_exercise_fraction,',',out(i)%pairs,',', &
            out(i)%training_pairs,',',out(i)%fit_rank,',',out(i)%status
    end do
end program gjr_garch_bermudan_cli
