program sabr_vanilla_cli
    use qf_equity, only: dp,qf_ok,status_name
    use qf_sabr, only: sabr_parameters,sabr_result,sabr_vanilla_price
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(sabr_parameters) :: p
    type(sabr_result) :: z
    type(exercise_schedule) :: schedule
    character(4096) :: input
    real(dp), allocatable :: decisions(:)
    real(dp) :: f,k,t,r,w
    integer :: n,nx,ny,nt,s,nd,u,i,j,st
    logical :: ok
    if (command_argument_count()/=1) error stop 'Usage: sabr_vanilla PANEL_FILE'
    call get_command_argument(1,input,status=st)
    if (st/=0) error stop 'Invalid panel filename'
    open(newunit=u,file=trim(input),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open panel'
    read(u,*,iostat=st) n,nx,ny,nt,w
    if (st/=0) error stop 'Expected CASES FORWARD_STEPS VOL_STEPS TIME_STEPS DOMAIN_SD'
    if (n<1.or.n>4096) error stop 'Invalid case count'
    ok=.true.
    print '(a)','case,price,forward_max,status'
    do i=1,n
        read(u,*,iostat=st) s,f,k,t,r,p%alpha,p%beta,p%nu,p%rho,nd
        if (st/=0) error stop 'Expected SIDE FORWARD STRIKE YEARS RATE ALPHA BETA NU RHO DECISIONS'
        if (nd<0.or.nd>1024) error stop 'Invalid exercise count'
        allocate(decisions(nd))
        do j=1,nd
            read(u,*,iostat=st) decisions(j)
            if (st/=0) error stop 'Expected exercise time'
        end do
        call make_exercise_schedule(decisions,schedule,st)
        if (st/=qf_ok) error stop 'Invalid exercise schedule'
        z=sabr_vanilla_price(s,f,k,t,r,p,nx,ny,nt,schedule,w)
        print '(i0,2(a,es23.15e3),2a)',i,',',z%price,',',z%forward_max,',',status_name(z%status)
        ok=ok.and.z%status==qf_ok
        deallocate(decisions)
    end do
    close(u)
    if (.not.ok) stop 2
end program
