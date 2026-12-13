program cir_hw_bermudan_compare
    use, intrinsic :: iso_fortran_env, only: input_unit,int64
    use qf_equity, only: dp,qf_ok
    use qf_cir_equity, only: cir_parameters,cir_bond_discount
    use qf_cir_hw_compare, only: cir_hw_match,match_cir_hw
    use qf_cir_hw_bermudan_compare, only: cir_hw_bermudan_result,compare_cir_hw_bermudan_strip
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_cash, only: cash_dividends,make_cash_dividends
    implicit none
    type(cir_parameters) :: p
    type(cir_hw_match) :: match
    type(cir_hw_bermudan_result), allocatable :: ans(:)
    type(exercise_schedule) :: schedule
    type(cash_dividends) :: cash
    character(16) :: arg
    logical :: with_cash
    real(dp), allocatable :: cash_times(:),cash_amounts(:)
    real(dp), allocatable :: dates(:),strike(:),ratio(:)
    integer, allocatable :: side(:)
    real(dp) :: spot,t,q,vol,scale,forward
    integer :: nx,nr,nt,train,paths,n,ne,i,ios,nc,pre
    integer(int64) :: seed
    arg=''
    if (command_argument_count()>1) error stop 'usage: cir_hw_bermudan_compare [--cash]'
    if (command_argument_count()==1) call get_command_argument(1,arg)
    if (arg/=''.and.arg/='--cash') error stop 'usage: cir_hw_bermudan_compare [--cash]'
    with_cash=arg=='--cash'
    read(input_unit,*,iostat=ios) spot,t,q,vol,p,nx,nr,nt,scale,train,paths,seed,ne,n
    if (ios/=0) error stop 'expected S T q vol r0 kappa theta eta rho NX NR NT scale NTRAIN NPATH seed NE N'
    if (n<1.or.n>256.or.ne<0.or.ne>256) error stop 'invalid contract or exercise count'
    allocate(dates(ne),side(n),strike(n),ratio(n))
    if (ne>0) read(input_unit,*) dates
    call make_exercise_schedule(dates,schedule,ios)
    if (ios/=qf_ok) error stop 'invalid exercise schedule'
    if (with_cash) then
        read(input_unit,*,iostat=ios) nc,pre
        if (ios/=0) error stop 'expected cash count and exercise-before-cash flag'
        if (nc<0.or.nc>256.or.(pre/=0.and.pre/=1)) error stop 'invalid cash count or timing flag'
        allocate(cash_times(nc),cash_amounts(nc))
        do i=1,nc
            read(input_unit,*) cash_times(i),cash_amounts(i)
        end do
        call make_cash_dividends(cash_times,cash_amounts,cash,ios)
        if (ios/=qf_ok) error stop 'invalid cash schedule'
    end if
    match=match_cir_hw(t,p)
    if (match%status/=qf_ok) error stop 'invalid model'
    forward=spot*exp(-q*t)/match%discount
    do i=1,n
        read(input_unit,*) side(i),ratio(i)
        strike(i)=ratio(i)*forward
    end do
    if (with_cash) then
        ans=compare_cir_hw_bermudan_strip(side,spot,strike,q,vol,match,schedule,train,paths,seed,nx,nr,nt,scale,cash,pre==1)
        print '(a,i0)', '# exercise_before_cash=',pre
        do i=1,nc
            print '(a,es25.16,a,es25.16,a,es25.16)', '# cash_time=',cash_times(i),',amount=',cash_amounts(i), &
                ',discount=',cir_bond_discount(cash_times(i),p)
        end do
    else
        ans=compare_cir_hw_bermudan_strip(side,spot,strike,q,vol,match,schedule,train,paths,seed,nx,nr,nt,scale)
    end if
    print '(a,es25.16)', '# forward=',forward
    print '(a,es25.16)', '# hw_fixed_rate_vol=',match%hw_variance_match_vol
    do i=1,ne
        print '(a,es25.16,a,es25.16)', '# exercise_time=',dates(i),',discount=',cir_bond_discount(dates(i),p)
    end do
    print '(a)', 'side,strike_ratio,strike,cir_european,cir_bermudan,hw_european,hw_bermudan,'// &
                 'cir_premium,hw_premium,cir_minus_hw_premium,hw_lsm_premium,hw_se,hw_grid_used,cir_status,hw_status'
    do i=1,n
        print '(i0,a,11(es25.16,a),i0,a,i0,a,i0)',side(i),',',ratio(i),',',strike(i),',',ans(i)%cir_european%price,',', &
            ans(i)%cir_bermudan%price,',',ans(i)%hw%european,',',ans(i)%hw%european+ans(i)%hw_premium,',',ans(i)%cir_premium,',', &
            ans(i)%hw_premium,',',ans(i)%premium_difference,',',ans(i)%hw_mc_premium,',',ans(i)%hw%standard_error,',', &
            merge(1,0,ans(i)%hw_grid_used),',', &
            ans(i)%cir_bermudan%status,',',ans(i)%hw%status
    end do
end program
