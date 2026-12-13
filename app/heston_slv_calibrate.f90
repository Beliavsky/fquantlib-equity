program heston_slv_calibrate
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface,make_heston_leverage,valid_heston_leverage
    use qf_heston_slv_calibration, only: project_heston_leverage,slv_projection_result
    use qf_heston_fd, only: heston_fd_result,heston_slv_fd_price_strip
    implicit none
    character(1024) :: name
    character :: c
    integer :: u,ios,nt,ns,nk,n,steps,paths,bins,seed,lag,nx,nv,nstep,i,j,side,m
    real(dp) :: spot,t,r,q
    real(dp), allocatable :: tau(:),s(:),vol(:,:),knots(:),k(:),spec_maturity(:)
    integer, allocatable :: sides(:),ids(:)
    logical, allocatable :: pending(:)
    type(heston_parameters) :: p
    type(heston_leverage_surface) :: target
    type(slv_projection_result) :: fit
    type(heston_fd_result), allocatable :: out(:),tmp(:)
    if (command_argument_count()/=1) error stop 'usage: heston_slv_calibrate INPUT.txt'
    call get_command_argument(1,name)
    open(newunit=u,file=trim(name),status='old',action='read')
    read(u,*,iostat=ios) nt,ns,nk,n,steps,paths,bins,seed,lag,nx,nv,nstep
    if (ios/=0) error stop 'expected NT NS NK N STEPS PATHS BINS SEED LAG NX NV NSTEPS'
    if (min(nt,ns,nk)<1.or.n<0.or.n>4096.or.nt>1000.or.ns>3000.or.nk>1000.or.lag<0.or.lag>1) &
        error stop 'invalid counts or mode'
    read(u,*,iostat=ios) spot,t,r,q,p
    if (ios/=0) error stop 'expected SPOT T R Q V0 KAPPA THETA SIGMA RHO'
    allocate(tau(nt),s(ns),vol(nt,ns),knots(nk),k(n),spec_maturity(n),sides(n),pending(n),out(n))
    read(u,*,iostat=ios) tau
    if (ios/=0) error stop 'invalid target times'
    read(u,*,iostat=ios) s
    if (ios/=0) error stop 'invalid target spots'
    do i=1,nt
        read(u,*,iostat=ios) vol(i,:)
        if (ios/=0) error stop 'invalid target row'
    end do
    read(u,*,iostat=ios) knots
    if (ios/=0) error stop 'invalid calibration spot grid'
    do i=1,n
        read(u,*,iostat=ios) c,k(i),spec_maturity(i)
        if (ios/=0) error stop 'expected side strike maturity'
        select case (c)
        case ('C','c'); sides(i)=qf_call
        case ('P','p'); sides(i)=qf_put
        case default; error stop 'expected side C or P'
        end select
        if (spec_maturity(i)<=0.or.spec_maturity(i)>t) error stop 'query outside calibrated time range'
    end do
    close(u)
    target=make_heston_leverage(tau,s,vol)
    if (.not.valid_heston_leverage(target)) error stop 'invalid target table'
    fit=project_heston_leverage(spot,t,r,q,p,target,knots,steps,paths,bins,seed,lag==1)
    print '(a,i0,a,i0,a,es24.15)', '# projection_status=',fit%status,',wing_knots=',fit%wing_knots, &
                                 ',max_forward_relative_error=',fit%max_forward_relative_error
    if (fit%status/=qf_ok) stop 2
    do i=1,size(fit%times)
        print '(a,*(es25.16,1x))', '# leverage ',fit%times(i),fit%factors(i,:)
    end do
    pending=.true.
    do i=1,n
        if (.not.pending(i)) cycle
        side=sides(i)
        ids=pack([(j,j=1,n)],pending.and.spec_maturity==spec_maturity(i).and.sides==side)
        m=size(ids)
        allocate(tmp(m))
        call heston_slv_fd_price_strip(side,spot,k(ids),spec_maturity(i),r,q,p,fit%leverage,tmp, &
                                       spot_steps=nx,variance_steps=nv,time_steps=nstep)
        out(ids)=tmp
        pending(ids)=.false.
        deallocate(tmp)
    end do
    print '(a)', 'row,price,status'
    do i=1,n
        print '(i0,a,es26.16,a,i0)',i,',',out(i)%price,',',out(i)%status
    end do
end program heston_slv_calibrate
