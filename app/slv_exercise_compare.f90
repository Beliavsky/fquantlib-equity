program slv_exercise_compare
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface,make_heston_leverage
    use qf_heston_slv_calibration, only: slv_projection_result,project_heston_leverage
    use qf_exercise, only: exercise_schedule,make_exercise_schedule,max_exercise_dates
    use qf_slv_exercise_compare, only: slv_exercise_comparison,compare_slv_exercise
    implicit none
    character(1024) :: file
    character :: cp
    integer :: nt,ns,nk,n,nd,nx,nv,lv_nx,nsfd,steps,paths,bins,seed,u,ios,i,st
    real(dp) :: s,t,r,q
    real(dp),allocatable :: times(:),spots(:),values(:,:),knots(:),k(:),dates(:)
    integer,allocatable :: sides(:)
    type(heston_parameters) :: p
    type(heston_leverage_surface) :: target
    type(slv_projection_result) :: fit
    type(exercise_schedule) :: exercise
    type(slv_exercise_comparison),allocatable :: out(:)
    if (command_argument_count()/=1) error stop 'usage: slv_exercise_compare INPUT.txt'
    call get_command_argument(1,file)
    open(newunit=u,file=trim(file),status='old',action='read')
    read(u,*,iostat=ios) nt,ns,nk,n,nd,steps,paths,bins,seed,nx,nv,lv_nx,nsfd
    if (ios/=0) error stop 'expected NT NS NK N ND STEPS PATHS BINS SEED SLV_NX SLV_NV LV_NX NSTEPS_FD'
    if (min(nt,ns,nk,n)<1.or.nt>1000.or.ns>3000.or.nk>1000.or.n>4096.or.nd<0.or.nd>max_exercise_dates) &
        error stop 'invalid counts'
    read(u,*,iostat=ios) s,t,r,q,p
    if (ios/=0) error stop 'expected SPOT T R Q V0 KAPPA THETA SIGMA RHO'
    allocate(times(nt),spots(ns),values(nt,ns),knots(nk),k(n),dates(nd),sides(n))
    read(u,*) times
    read(u,*) spots
    do i=1,nt
        read(u,*) values(i,:)
    end do
    read(u,*) knots
    if (nd>0) read(u,*) dates
    do i=1,n
        read(u,*) cp,k(i)
        select case(cp)
        case ('C','c'); sides(i)=qf_call
        case ('P','p'); sides(i)=qf_put
        case default; error stop 'side must be C or P'
        end select
    end do
    close(u)
    call make_exercise_schedule(dates,exercise,st)
    if (st/=qf_ok) error stop 'invalid exercise schedule'
    target=make_heston_leverage(times,spots,values)
    fit=project_heston_leverage(s,t,r,q,p,target,knots,steps,paths,bins,seed)
    print '(a,i0,a,es24.15)', '# calibration_status=',fit%status,',max_forward_relative_error=',fit%max_forward_relative_error
    if (fit%status/=qf_ok) stop 2
    out=compare_slv_exercise(sides,s,k,t,r,q,p,fit%leverage,exercise,times,spots,values,nx,nv,lv_nx,nsfd)
    print '(a)', 'row,local_european,local_bermudan,slv_european,slv_bermudan,local_premium,slv_premium,'// &
        'european_gap,premium_gap,status'
    do i=1,n
        print '(i0,a,8(es25.16,a),i0)', i,',',out(i)%local_european,',',out(i)%local_bermudan,',', &
            out(i)%slv_european,',',out(i)%slv_bermudan,',',out(i)%local_premium,',',out(i)%slv_premium,',', &
            out(i)%slv_european-out(i)%local_european,',',out(i)%slv_premium-out(i)%local_premium,',',out(i)%status
    end do
end program slv_exercise_compare
