program heston_cos_strip
    use, intrinsic :: iso_fortran_env, only: input_unit,int64
    use qf_equity, only: dp
    use qf_heston, only: heston_parameters,heston_result,heston_cos_price_strip, &
                         heston_price_strip,heston_tail_price_strip,heston_efgl_price_strip,heston_angled_price_strip
    implicit none
    type(heston_parameters) :: model
    type(heston_result), allocatable :: out(:)
    integer, allocatable :: side(:),tilt(:)
    real(dp), allocatable :: strike(:)
    real(dp) :: spot,t,r,q,tol,start,finish
    integer :: n,repeats,ios,i,fallbacks
    integer(int64) :: evals
    logical :: asym
    logical, allocatable :: accepted(:)
    character(32) :: mode
    mode='cos'
    if (command_argument_count()>1) error stop 'usage: heston_cos_strip [cos|fourier|tail|efgl|angled|optimal]'
    if (command_argument_count()==1) call get_command_argument(1,mode)
    select case(mode)
    case('cos','fourier','tail','efgl','angled','optimal')
    case default
        error stop 'expected cos, fourier, tail, efgl, angled or optimal'
    end select
    read(input_unit,*,iostat=ios) spot,t,r,q,model,tol,n,repeats
    if (ios/=0) error stop 'expected spot T r q v0 kappa theta sigma rho tolerance count repeats'
    if (n<1.or.n>10000.or.repeats<1.or.repeats>5000) error stop 'invalid count or repeats'
    allocate(side(n),strike(n),out(n),tilt(n),accepted(n))
    do i=1,n
        read(input_unit,*,iostat=ios) side(i),strike(i)
        if (ios/=0) error stop 'expected side (+1 call, -1 put) and strike'
    end do
    call cpu_time(start)
    do i=1,repeats
        if (mode=='cos') then
            call heston_cos_price_strip(side,spot,strike,t,r,q,model,out,evals,fallbacks,tol)
        else if (mode=='efgl') then
            call heston_efgl_price_strip(side,spot,strike,t,r,q,model,out,evals,fallbacks,tol)
        else if (mode=='angled'.or.mode=='optimal') then
            call heston_angled_price_strip(side,spot,strike,t,r,q,model,out,evals,fallbacks,tol, &
                                            automatic=mode=='optimal',tilt=tilt,used_asymptotic=asym,accepted=accepted)
        else if (mode=='tail') then
            call heston_tail_price_strip(side,spot,strike,t,r,q,model,out,evals,fallbacks,tol)
        else
            call heston_price_strip(side,spot,strike,t,r,q,model,out,evals,fallbacks,tol,fast_quadrature=.true.)
        end if
    end do
    call cpu_time(finish)
    print '(a,a,a,es16.8,a,i0,a,i0)', '# method=',trim(mode),',cpu_seconds=',finish-start,',evaluations=',evals, &
                                     ',fallbacks=',fallbacks
    if (mode=='angled'.or.mode=='optimal') then
        print '(a)', 'side,strike,price,estimated_error,status,tilt,asymptotic,contour_accepted'
        do i=1,n
            print '(i0,a,3(es25.16e3,a),i0,a,i0,a,l1,a,l1)',side(i),',',strike(i),',',out(i)%price,',', &
                out(i)%estimated_error,',',out(i)%status,',',tilt(i),',',asym,',',accepted(i)
        end do
    else
        print '(a)', 'side,strike,price,estimated_error,status'
        do i=1,n
            print '(i0,a,3(es25.16e3,a),i0)',side(i),',',strike(i),',',out(i)%price,',',out(i)%estimated_error,',',out(i)%status
        end do
    end if
end program
