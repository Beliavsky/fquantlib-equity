program cir_equity
    use, intrinsic :: iso_fortran_env, only: input_unit
    use qf_equity, only: dp,qf_ok
    use qf_cir_equity, only: cir_parameters,cir_equity_result,cir_equity_price,cir_bond_discount, &
                             exercise_schedule,make_exercise_schedule,cash_dividends,make_cash_dividends, &
                             cir_equity_market,make_cir_equity_market,cir_equity_term_price
    implicit none
    type(cir_parameters) :: p
    type(cir_equity_result) :: result
    type(exercise_schedule) :: schedule
    type(cash_dividends) :: dividends
    type(cir_equity_market) :: market
    real(dp),allocatable :: date(:),cash_date(:),amount(:),ends(:),yields(:),vols(:)
    character(len=16) :: arg
    logical :: term,theta
    real(dp) :: spot,t,q,vol,k
    integer :: nx,nr,nt,ne,nc,am,before,n,i,side,ios,nm
    term=.false.
    theta=.false.
    do i=1,command_argument_count()
        call get_command_argument(i,arg,status=ios)
        if (ios/=0) error stop "expected [--term] [--theta]"
        select case(arg)
        case("--term")
            term=.true.
        case("--theta")
            theta=.true.
        case default
            error stop "expected [--term] [--theta]"
        end select
    end do
    read(input_unit,*,iostat=ios) spot,t,q,vol,p,nx,nr,nt,ne,nc,am,before,n
    if (ios/=0) error stop 'expected spot T q vol r0 kappa theta eta rho NX NR NT NE NC AM PRE N'
    if (min(ne,nc)<0.or.ne>4096.or.nc>256.or.n<1.or.n>1024) error stop 'invalid counts'
    if (min(am,before)<0.or.max(am,before)>1.or.(am==1.and.ne>0)) error stop 'invalid exercise mode'
    allocate(date(ne),cash_date(nc),amount(nc))
    if (term) then
        read(input_unit,*,iostat=ios) nm
        if (ios/=0) error stop 'expected number of equity regimes'
        if (nm<1.or.nm>4096) error stop 'invalid number of equity regimes'
        allocate(ends(nm),yields(nm),vols(nm))
        do i=1,nm
            read(input_unit,*,iostat=ios) ends(i),yields(i),vols(i)
            if (ios/=0) error stop 'expected end_time yield volatility'
        end do
        call make_cir_equity_market(ends,yields,vols,market,ios)
        if (ios/=qf_ok) error stop 'invalid equity regimes'
    end if
    if (ne>0) read(input_unit,*) date
    do i=1,nc
        read(input_unit,*) cash_date(i),amount(i)
    end do
    call make_exercise_schedule(date,schedule,ios)
    if (ios/=qf_ok) error stop 'invalid exercise schedule'
    call make_cash_dividends(cash_date,amount,dividends,ios)
    if (ios/=qf_ok) error stop 'invalid cash schedule'
    print '(a,es24.15)', '# bond_discount=',cir_bond_discount(t,p)
    if (theta) then
        print '(a)', 'side,strike,price,delta,gamma,rate_max,status,steps,theta'
    else
        print '(a)', 'side,strike,price,delta,gamma,rate_max,status,steps'
    end if
    do i=1,n
        read(input_unit,*) side,k
        if (term) then
            if (ne>0) then
                result=cir_equity_term_price(side,spot,k,t,p,market,exercise=schedule,dividends=dividends, &
                                             before_cash=before==1,spot_steps=nx,rate_steps=nr,time_steps=nt)
            else
                result=cir_equity_term_price(side,spot,k,t,p,market,american=am==1,dividends=dividends, &
                                             before_cash=before==1,spot_steps=nx,rate_steps=nr,time_steps=nt)
            end if
        else if (ne>0) then
            result=cir_equity_price(side,spot,k,t,q,vol,p,exercise=schedule,dividends=dividends,before_cash=before==1, &
                                    spot_steps=nx,rate_steps=nr,time_steps=nt)
        else if (nc>0) then
            result=cir_equity_price(side,spot,k,t,q,vol,p,american=am==1,dividends=dividends,before_cash=before==1, &
                                    spot_steps=nx,rate_steps=nr,time_steps=nt)
        else
            result=cir_equity_price(side,spot,k,t,q,vol,p,american=am==1,spot_steps=nx,rate_steps=nr,time_steps=nt)
        end if
        if (theta) then
            print '(i0,a,5(es25.16,a),i0,a,i0,a,es25.16)',side,',',k,',',result%price,',',result%delta,',', &
                  result%gamma,',',result%rate_max,',',result%status,',',result%steps,',',result%theta
        else
            print '(i0,a,5(es25.16,a),i0,a,i0)',side,',',k,',',result%price,',',result%delta,',',result%gamma,',', &
                                                result%rate_max,',',result%status,',',result%steps
        end if
    end do
end program
