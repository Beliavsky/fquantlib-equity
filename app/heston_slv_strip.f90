program heston_slv_strip
    use qf_equity, only: dp, qf_ok, qf_call, qf_put
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface, make_heston_leverage, valid_heston_leverage
    use qf_heston_fd, only: heston_fd_result, heston_slv_fd_price_strip
    use qf_exercise, only: exercise_schedule, make_exercise_schedule, max_exercise_dates
    implicit none
    integer :: u, ios, n, nt, ns, ne, nx, nv, nstep, i, j, count_side, st, side
    real(dp) :: spot, t, r, q
    real(dp), allocatable :: times(:), spots(:), values(:,:), decisions(:), k(:)
    integer, allocatable :: sides(:), ids(:)
    type(heston_parameters) :: model
    type(heston_leverage_surface) :: lev
    type(exercise_schedule) :: exercise
    type(heston_fd_result), allocatable :: out(:), tmp(:)
    character(1024) :: path
    character :: c
    if (command_argument_count()/=1) error stop 'usage: heston_slv_strip INPUT.txt'
    call get_command_argument(1,path)
    open(newunit=u,file=trim(path),status='old',action='read')
    read(u,*,iostat=ios) n,nt,ns,ne,nx,nv,nstep
    if (ios/=0) error stop 'expected N NT NS NE NX NV NSTEPS'
    if (n<1.or.n>4096.or.nt<1.or.nt>1000.or.ns<1.or.ns>3000.or.ne<0.or.ne>max_exercise_dates) &
        error stop 'invalid counts'
    read(u,*,iostat=ios) spot,t,r,q,model
    if (ios/=0) error stop 'expected SPOT T R Q V0 KAPPA THETA SIGMA RHO'
    allocate(times(nt),spots(ns),values(nt,ns),decisions(ne),k(n),sides(n),out(n))
    read(u,*,iostat=ios) times
    if (ios/=0) error stop 'invalid leverage times'
    read(u,*,iostat=ios) spots
    if (ios/=0) error stop 'invalid leverage spots'
    do i=1,nt
        read(u,*,iostat=ios) values(i,:)
        if (ios/=0) error stop 'invalid leverage row'
    end do
    lev=make_heston_leverage(times,spots,values)
    if (.not.valid_heston_leverage(lev)) error stop 'invalid leverage surface'
    if (ne>0) then
        read(u,*,iostat=ios) decisions
        if (ios/=0) error stop 'invalid exercise times'
    end if
    call make_exercise_schedule(decisions,exercise,st)
    if (st/=qf_ok) error stop 'invalid exercise schedule'
    do i=1,n
        read(u,*,iostat=ios) c,k(i)
        if (ios/=0) error stop 'invalid option row'
        select case (c)
        case ('C','c'); sides(i)=qf_call
        case ('P','p'); sides(i)=qf_put
        case default; error stop 'expected C or P'
        end select
    end do
    close(u)
    do side=qf_put,qf_call,2
        count_side=count(sides==side)
        if (count_side==0) cycle
        ids=pack([(i,i=1,n)],sides==side)
        allocate(tmp(count_side))
        call heston_slv_fd_price_strip(side,spot,k(ids),t,r,q,model,lev,tmp,spot_steps=nx, &
                                       variance_steps=nv,time_steps=nstep,exercise=exercise)
        do j=1,count_side
            out(ids(j))=tmp(j)
        end do
        deallocate(tmp)
    end do
    print '(a)', 'row,price,status'
    do i=1,n
        print '(i0,a,es25.16,a,i0)',i,',',out(i)%price,',',out(i)%status
    end do
end program heston_slv_strip
