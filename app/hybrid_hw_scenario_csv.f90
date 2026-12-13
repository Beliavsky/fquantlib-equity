program hybrid_hw_scenario_csv
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use, intrinsic :: iso_fortran_env, only: error_unit,iostat_end,int64
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_cash, only: max_cash_events
    use qf_dates, only: iso_day,actual_365_fixed
    use qf_discount, only: discount_curve,make_discount_curve,curve_status_name
    use qf_chain_text, only: read_record,split_fields,parse_real,valid_id,csv_real,record_too_long
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_dated_calendar_leg,hybrid_hw_scenario_result, &
        hybrid_hw_market_shock,hybrid_hw_dated_calendar_scenarios, &
        hybrid_hw_dated_calendar_greeks,hybrid_hw_portfolio_greeks,hybrid_hw_bump_estimate, &
        hybrid_hw_bsm_scenario,hybrid_hw_bsm_leg,hybrid_hw_dated_calendar_bsm,hybrid_hw_bsm_status_name, &
        hybrid_hw_dated_calendar_heston,hybrid_hw_dated_calendar_mixed,hybrid_hw_dated_calendar_cv, &
        hybrid_engine_mc,hybrid_engine_bsm,hybrid_engine_heston,hybrid_hw_cv_diagnostic
    use qf_mc_random, only: mc_seed_limit
    implicit none
    integer, parameter :: leg_limit=256,scenario_limit=64,pillar_limit=512,exercise_limit=256
    type csv_input
        character(:), allocatable :: path
        integer :: unit=0,line=0
    end type
    type curve_rows
        integer :: n=0
        integer :: days(pillar_limit)
        real(dp) :: factors(pillar_limit)
    end type
    type(csv_input) :: input
    type(hybrid_hw_dated_calendar_leg) :: legs(leg_limit)
    type(hybrid_hw_model) :: model
    type(hybrid_hw_market_shock) :: equity_shocks(scenario_limit)
    type(hybrid_hw_scenario_result), allocatable :: report(:)
    type(hybrid_hw_portfolio_greeks) :: risk
    type(hybrid_hw_bsm_scenario), allocatable :: benchmark(:)
    type(discount_curve) :: rates(scenario_limit),yields(scenario_limit)
    type(curve_rows), allocatable :: pillars(:,:)
    character(64) :: fields(16),leg_id(leg_limit),scenario_id(scenario_limit)
    character(:), allocatable :: path,benchmark_name
    integer :: n,ns,ncash,argc,asof,last,training,pricing,steps,seed
    integer :: ex_count(leg_limit),ex_days(exercise_limit,leg_limit),cash_day(max_cash_events)
    integer :: i,j,k,c,s,d,temp_day
    real(dp) :: m(11),shock(2,scenario_limit),cash(max_cash_events,scenario_limit)
    real(dp) :: temp_amount(scenario_limit),qty,mult
    logical :: provided(max_cash_events,scenario_limit),extended,risk_mode
    integer, parameter :: analytic_compare=1,analytic_only=2
    integer :: scenario_fields,benchmark_mode,engines(leg_limit)
    logical :: mixed_mode,cv_mode,stopping_mode,cv_used(leg_limit)
    type(hybrid_hw_cv_diagnostic) :: cv_diagnostics(scenario_limit)
    real(dp) :: cv_beta
    integer :: cv_paths
    real(dp) :: spot_bump,vol_bump

    argc=command_argument_count()
    if (argc==1) then
        if (arg(1)=='--help') then
            call usage()
            stop
        end if
    end if
    risk_mode=.false.
    mixed_mode=.false.
    cv_mode=.false.
    stopping_mode=.false.
    benchmark_mode=0
    benchmark_name='bsm'
    if (argc>3) then
        path=arg(argc)
        if (path=='--european-cv' .or. path=='--stopping-cv') then
            stopping_mode=path=='--stopping-cv'
            cv_mode=.true.
            argc=argc-1
        else if (path=='--mixed') then
            mixed_mode=.true.
            argc=argc-1
        else if (index(path,'--greeks=')==1) then
            risk_mode=.true.
            argc=argc-1
            if (.not. split_risk_bumps(path(10:),spot_bump,vol_bump)) &
                call fail('Expected --greeks=SPOT_PCT,VOL_POINTS with two positive bump sizes')
        else if (index(path,'--bsm-hw=')==1 .or. index(path,'--heston-hw=')==1) then
            argc=argc-1
            if (index(path,'--heston-hw=')==1) benchmark_name='heston_hw'
            select case(path(index(path,'=')+1:))
            case('compare')
                benchmark_mode=analytic_compare
            case('only')
                benchmark_mode=analytic_only
            case default
                call fail('Expected compare or only after the analytic benchmark flag')
            end select
        end if
    end if
    if (argc<3 .or. argc>6) then
        call usage()
        stop 2
    end if

    call begin(input,arg(3),'valuation,spot,rate,yield,v0,kappa,theta,vol_of_vol,rho_sv,hw_a,hw_vol,rho_sr,'// &
        'training,pricing,steps,seed')
    if (.not. next(input,fields)) call fail('Expected one model row',input)
    asof=date_field(fields(1),'valuation',input)
    do i=1,size(m)
        m(i)=number(fields(i+1),'model field '//itoa(i+1),input)
    end do
    if (m(1)<1.e-12_dp .or. m(1)>1.e12_dp) call fail('Spot must be between 1e-12 and 1e12',input)
    if (any(abs(m(2:3))>.5_dp)) call fail('Flat rate and yield must be between -0.5 and 0.5',input)
    if (any(m(4:7)<0) .or. any(m(4:7)>100)) call fail('Heston variances, kappa and vol_of_vol must be in [0,100]',input)
    if (abs(m(8))>=1 .or. abs(m(11))>1) call fail('Correlation outside supported range',input)
    if (m(8)**2+m(11)**2>1+4*epsilon(1._dp)) call fail('Squared correlations must sum to at most 1',input)
    if (m(9)<0 .or. m(9)>25 .or. m(10)<0 .or. m(10)>1) call fail('Hull-White parameters outside supported range',input)
    training=integer_field(fields(13),'training',0,2000000,input)
    pricing=integer_field(fields(14),'pricing',2,2000000,input)
    steps=integer_field(fields(15),'steps',1,16384,input)
    seed=integer_field(fields(16),'seed',0,int(min(mc_seed_limit-1,2147483647_int64)),input)
    if (next(input,fields)) call fail('Expected exactly one model row',input)
    close(input%unit)
    model=hybrid_hw_model(heston_parameters(m(4),m(5),m(6),m(7),m(8)),heston_hw_rate_parameters(m(9),m(10)), &
        m(2),m(3),m(11),0._dp)

    call begin(input,arg(1),'id,side,strike,expiry,quantity,multiplier,exercise_cash,expiry_cash')
    n=0
    do while (next(input,fields(:8)))
        if (n==leg_limit) call fail('Too many positions (limit 256)',input)
        if (.not. valid_id(fields(1)) .or. fields(1)=='TOTAL' .or. any(leg_id(:n)==fields(1))) &
            call fail('Invalid, duplicate or reserved position ID: '//trim(fields(1)),input)
        n=n+1
        leg_id(n)=fields(1)
        select case(fields(2))
        case('C','c')
            legs(n)%side=qf_call
        case('P','p')
            legs(n)%side=qf_put
        case default
            call fail('Side must be C or P',input)
        end select
        legs(n)%strike=number(fields(3),'strike',input)
        if (legs(n)%strike<1.e-12_dp .or. legs(n)%strike>1.e12_dp) call fail('Strike outside supported range',input)
        legs(n)%expiry=date_field(fields(4),'expiry',input)
        if (legs(n)%expiry<=asof .or. legs(n)%expiry>asof+18250) call fail('Expiry must be after valuation, within 50 years',input)
        qty=number(fields(5),'quantity',input)
        mult=number(fields(6),'multiplier',input)
        if (abs(qty)>1.e12_dp .or. mult<=0 .or. mult>1.e12_dp) call fail('Quantity or multiplier outside supported range',input)
        legs(n)%quantity=qty*mult
        if (abs(legs(n)%quantity)>1.e12_dp) call fail('Absolute scaled quantity must not exceed 1e12',input)
        legs(n)%exercise_before_cash=pre_cash(fields(7),input)
        legs(n)%expiry_before_cash=pre_cash(fields(8),input)
    end do
    if (n==0) call fail('No positions',input)
    close(input%unit)
    last=maxval(legs(:n)%expiry)

    call begin(input,arg(2),'id,rate_bp,yield_bp','id,rate_bp,yield_bp,spot_pct,initial_vol_points',extended)
    scenario_fields=merge(5,3,extended)
    ns=1
    scenario_id(1)='BASE'
    shock(:,1)=0
    do while (next(input,fields(:scenario_fields)))
        if (ns==scenario_limit) call fail('Too many scenarios (limit 63 shocks plus BASE)',input)
        if (.not. valid_id(fields(1)) .or. any(scenario_id(:ns)==fields(1))) &
            call fail('Invalid, duplicate or reserved scenario ID: '//trim(fields(1)),input)
        ns=ns+1
        scenario_id(ns)=fields(1)
        shock(:,ns)=[number(fields(2),'rate_bp',input),number(fields(3),'yield_bp',input)]*.0001_dp
        if (any(abs(shock(:,ns))>.5_dp)) call fail('A parallel bump cannot exceed 5000 bp in absolute value',input)
        if (extended) then
            equity_shocks(ns)%spot_pct=number(fields(4),'spot_pct',input)
            equity_shocks(ns)%initial_vol_points=number(fields(5),'initial_vol_points',input)
        end if
    end do
    close(input%unit)

    ex_count=0
    path='-'
    if (argc>=4) path=arg(4)
    if (path/='-') then
        call begin(input,path,'id,date')
        do while (next(input,fields(:2)))
            i=findloc(leg_id(:n),fields(1),dim=1)
            if (i==0) call fail('Unknown position ID: '//trim(fields(1)),input)
            d=date_field(fields(2),'exercise date',input)
            if (d<asof .or. d>=legs(i)%expiry) call fail('Exercise must be on/after valuation and before that leg expires',input)
            k=ex_count(i)
            if (k==exercise_limit) call fail('Too many exercise dates for '//trim(fields(1)),input)
            if (k>0) then
                if (d<=ex_days(k,i)) call fail('Exercise dates must be strictly increasing per position',input)
            end if
            ex_days(k+1,i)=d
            ex_count(i)=k+1
        end do
        if (any(ex_count>0) .and. training<32 .and. benchmark_mode/=analytic_only) &
            call fail('Bermudan positions require at least 32 training paths',input)
        close(input%unit)
        do i=1,n
            if (ex_count(i)>0) legs(i)%exercise_days=ex_days(:ex_count(i),i)
        end do
    end if

    allocate(pillars(2,ns))
    path='-'
    if (argc>=5) path=arg(5)
    if (path/='-') then
        call begin(input,path,'scenario,kind,date,discount_factor')
        do while (next(input,fields(:4)))
            s=scenario_index(fields(1),input)
            select case(fields(2))
            case('rate')
                c=1
            case('yield')
                c=2
            case default
                call fail('Curve kind must be rate or yield',input)
            end select
            d=date_field(fields(3),'curve date',input)
            if (d<=asof .or. d>asof+36500) call fail('Curve dates must be after valuation and within 100 years',input)
            k=pillars(c,s)%n
            if (k==pillar_limit) call fail('Too many curve pillars (limit 512)',input)
            if (k>0) then
                if (d<=pillars(c,s)%days(k)) call fail('Curve dates must be strictly increasing per scenario and kind',input)
            end if
            pillars(c,s)%days(k+1)=d
            pillars(c,s)%factors(k+1)=number(fields(4),'discount_factor',input)
            if (pillars(c,s)%factors(k+1)<1.e-100_dp .or. pillars(c,s)%factors(k+1)>1.e100_dp) &
                call fail('Discount factor must be positive and in [1e-100,1e100]',input)
            pillars(c,s)%n=k+1
        end do
        close(input%unit)
    end if
    do i=1,ns
        call build_curve(1,i,rates(i))
        call build_curve(2,i,yields(i))
    end do

    ncash=0
    cash=0
    provided=.false.
    path='-'
    if (argc>=6) path=arg(6)
    if (path/='-') then
        call begin(input,path,'scenario,ex_date,amount')
        do while (next(input,fields(:3)))
            s=scenario_index(fields(1),input)
            d=date_field(fields(2),'ex_date',input)
            if (d<=asof .or. d>last) call fail('Cash date must be after valuation and on/before the latest expiry',input)
            j=findloc(cash_day(:ncash),d,dim=1)
            if (j==0) then
                if (ncash==max_cash_events) call fail('Too many different cash dates (limit 256)',input)
                ncash=ncash+1
                j=ncash
                cash_day(j)=d
            end if
            if (provided(j,s)) call fail('Duplicate scenario and cash date',input)
            cash(j,s)=number(fields(3),'cash amount',input)
            if (cash(j,s)<0 .or. cash(j,s)>1.e100_dp) call fail('Cash amount outside supported range',input)
            provided(j,s)=.true.
        end do
        close(input%unit)
        do s=2,ns
            where (.not. provided(:ncash,s)) cash(:ncash,s)=cash(:ncash,1)
        end do
        do i=2,ncash
            temp_day=cash_day(i)
            temp_amount(:ns)=cash(i,:ns)
            j=i
            do while (j>1)
                if (cash_day(j-1)<=temp_day) exit
                cash_day(j)=cash_day(j-1)
                cash(j,:ns)=cash(j-1,:ns)
                j=j-1
            end do
            cash_day(j)=temp_day
            cash(j,:ns)=temp_amount(:ns)
        end do
    end if

    if (risk_mode) then
        risk=hybrid_hw_dated_calendar_greeks(legs(:n),m(1),model,asof,rates(1),yields(1),training,pricing,steps, &
            seed,spot_bump,vol_bump,cash_day(:ncash),cash(:ncash,1))
        print '(a)', 'risk,status,estimate,se,half_bump,coarse_estimate,coarse_se,half_minus_full,half_minus_full_se'
        call print_bump('delta',risk%delta)
        call print_bump('initial_vega',risk%initial_vega)
        if (risk%delta%status/=qf_ok .or. risk%initial_vega%status/=qf_ok) then
            write(error_unit,'(a)') 'At least one Greek could not be estimated; see CSV status.'
            stop 2
        end if
        stop
    end if

    if (benchmark_mode/=0 .and. benchmark_name=='heston_hw') then
        benchmark=hybrid_hw_dated_calendar_heston(legs(:n),m(1),model,asof,rates(:ns),yields(:ns), &
            cash_day(:ncash),cash(:ncash,:ns),equity_shocks=equity_shocks(:ns))
    else if (benchmark_mode/=0) then
        benchmark=hybrid_hw_dated_calendar_bsm(legs(:n),m(1),model,asof,rates(:ns),yields(:ns), &
            cash_day(:ncash),cash(:ncash,:ns),equity_shocks=equity_shocks(:ns))
    end if
    if (cv_mode) then
        allocate(report(ns))
        call hybrid_hw_dated_calendar_cv(legs(:n),m(1),model,asof,rates(:ns),yields(:ns),training,pricing,steps, &
            seed,report,cv_used(:n),cv_beta,cv_paths,cash_day(:ncash),cash(:ncash,:ns),equity_shocks(:ns), &
            stopping=stopping_mode,diagnostics=cv_diagnostics(:ns))
    else if (mixed_mode) then
        allocate(report(ns))
        call hybrid_hw_dated_calendar_mixed(legs(:n),m(1),model,asof,rates(:ns),yields(:ns),training,pricing,steps, &
            seed,report,engines(:n),cash_day(:ncash),cash(:ncash,:ns),equity_shocks(:ns))
    else if (benchmark_mode/=analytic_only) then
        report=hybrid_hw_dated_calendar_scenarios(legs(:n),m(1),model,asof,rates(:ns),yields(:ns),training,pricing,steps, &
            seed,cash_day(:ncash),cash(:ncash,:ns),equity_shocks=equity_shocks(:ns))
    end if
    call write_report()

contains
    subroutine write_report()
        character(*), parameter :: mc_head=&
            'status,unit_price,position_value,pnl,portfolio_se,paired_pnl_se,early_exercise_fraction'
        character(:), allocatable :: row,mode,analytic_head,cmp_head,prefix
        type(hybrid_hw_bsm_leg) :: bs
        real(dp) :: unit_price,value,pnl,nan
        integer :: i,j,stat
        logical :: bad
        nan=ieee_value(0._dp,ieee_quiet_nan)
        prefix=benchmark_name//'_'
        analytic_head=prefix//'status,'//prefix//'model,'//prefix//'unit_price,'//prefix//'position_value,'//prefix//'pnl'
        prefix='mc_minus_'//prefix
        cmp_head=prefix//'unit_price,'//prefix//'position_value,'//prefix//'pnl'
        select case(benchmark_mode)
        case(analytic_only)
            print '(a)', 'scenario,id,'//analytic_head
        case(analytic_compare)
            print '(a)', 'scenario,id,'//mc_head//','//analytic_head//','//cmp_head
        case default
            if (stopping_mode) then
                print '(a)', 'scenario,id,'//mc_head//',stopping_cv,cv_beta,cv_pilot_paths,'// &
                    'cv_pilot_mean,cv_pilot_se,cv_pilot_pnl,cv_pilot_pnl_se'
            else if (cv_mode) then
                print '(a)', 'scenario,id,'//mc_head//',european_cv,cv_beta,cv_pilot_paths'
            else if (mixed_mode) then
                print '(a)', 'scenario,id,'//mc_head//',engine'
            else
                print '(a)', 'scenario,id,'//mc_head
            end if
        end select
        bad=.false.
        do j=1,ns
            if (benchmark_mode==analytic_only) then
                bad=bad .or. benchmark(j)%total%status/=qf_ok
            else
                bad=bad .or. report(j)%status/=qf_ok
            end if
            do i=1,n+1
                if (i==n+1) then
                    row=trim(scenario_id(j))//',TOTAL'
                else
                    row=trim(scenario_id(j))//','//trim(leg_id(i))
                end if
                unit_price=nan
                value=nan
                pnl=nan
                if (benchmark_mode/=analytic_only) then
                    stat=report(j)%status
                    if (mixed_mode .and. i<=n) then
                        if (allocated(report(j)%legs)) stat=report(j)%legs(i)%status
                    end if
                    row=row//','//curve_status_name(stat)
                    if (stat/=qf_ok) then
                        row=row//',,,,,,'
                    else if (i==n+1) then
                        value=report(j)%price
                        pnl=report(j)%pnl
                        row=row//',,'//csv_real(value)//','//csv_real(pnl)//','// &
                            csv_real(report(j)%standard_error)//','//csv_real(report(j)%paired_error)//','
                    else
                        unit_price=report(j)%legs(i)%price
                        value=unit_price*legs(i)%quantity
                        pnl=report(j)%leg_pnl(i)
                        row=row//','//csv_real(unit_price)//','//csv_real(value)//','//csv_real(pnl)//',,,'// &
                            csv_real(report(j)%legs(i)%early_fraction)
                    end if
                end if
                if (benchmark_mode/=0) then
                    if (i==n+1) then
                        bs=benchmark(j)%total
                    else
                        bs=benchmark(j)%legs(i)
                    end if
                    row=row//','//hybrid_hw_bsm_status_name(bs%status)
                    if (bs%status/=qf_ok) then
                        row=row//',,,,'
                    else
                        mode='frozen_initial_vol'
                        if (benchmark(j)%exact_model) mode='same_model'
                        row=row//','//mode//','//csv_real(bs%unit_price)//','// &
                            csv_real(bs%position_value)//','//csv_real(bs%pnl)
                    end if
                    if (benchmark_mode==analytic_compare) row=row//','//price_difference(unit_price,bs%unit_price)//','// &
                        price_difference(value,bs%position_value)//','//price_difference(pnl,bs%pnl)
                end if
                if (mixed_mode) then
                    if (i==n+1) then
                        if (all(engines(:n)==engines(1))) then
                            row=row//','//engine_name(engines(1))
                        else
                            row=row//',mixed'
                        end if
                    else
                        row=row//','//engine_name(engines(i))
                    end if
                end if
                if (cv_mode) then
                    if (i==n+1) then
                        if (any(cv_used(:n))) then
                            row=row//',applied,'//csv_real(cv_beta)//','//itoa(cv_paths)
                        else
                            row=row//',not_applied,0,'//itoa(cv_paths)
                        end if
                    else if (cv_used(i)) then
                        row=row//',applied,,'
                    else
                        row=row//',not_applied,,'
                    end if
                end if
                if (stopping_mode) then
                    if (i==n+1 .and. cv_diagnostics(j)%available) then
                        row=row//','//csv_real(cv_diagnostics(j)%mean)//','//csv_real(cv_diagnostics(j)%standard_error)// &
                            ','//csv_real(cv_diagnostics(j)%paired_change)//','//csv_real(cv_diagnostics(j)%paired_error)
                    else
                        row=row//',,,,'
                    end if
                end if
                print '(a)', row
            end do
        end do
        if (bad) then
            write(error_unit,'(a)') 'One or more scenario portfolios did not price completely; see CSV status.'
            stop 2
        end if
    end subroutine write_report

    pure function engine_name(engine) result(name)
        integer, intent(in) :: engine
        character(:), allocatable :: name
        select case(engine)
        case(hybrid_engine_bsm)
            name='bsm_hw'
        case(hybrid_engine_heston)
            name='heston_hw'
        case(hybrid_engine_mc)
            name='monte_carlo'
        case default
            name=''
        end select
    end function engine_name

    pure function price_difference(mc,bs) result(field)
        real(dp), intent(in) :: mc,bs
        character(:), allocatable :: field
        field=''
        if (all(ieee_is_finite([mc,bs]))) field=csv_real(mc-bs)
    end function price_difference

    subroutine usage()
        write(error_unit,'(a)') 'Usage: hybrid_hw_scenario_csv POSITIONS.csv SCENARIOS.csv MODEL.csv '// &
            '[EXERCISE.csv|- [CURVES.csv|- [DIVIDENDS.csv|-]]] '// &
            '[--mixed | --european-cv | --stopping-cv | --greeks=SPOT_PCT,VOL_POINTS | '// &
            '--bsm-hw=compare|only | --heston-hw=compare|only]'
    end subroutine usage

    logical function split_risk_bumps(spec,spot_pct,vol_points) result(ok)
        character(*), intent(in) :: spec
        real(dp), intent(out) :: spot_pct,vol_points
        character(64) :: cells(2)
        call split_fields(spec,cells,ok)
        if (.not. ok) return
        call parse_real(cells(1),spot_pct,ok)
        if (.not. ok) return
        call parse_real(cells(2),vol_points,ok)
        if (.not. ok) return
        ok=spot_pct>0 .and. vol_points>0
    end function split_risk_bumps

    subroutine print_bump(name,bump)
        character(*), intent(in) :: name
        type(hybrid_hw_bump_estimate), intent(in) :: bump
        print '(a)', name//','//curve_status_name(bump%status)//','//csv_real(bump%estimate)//','// &
            csv_real(bump%standard_error)//','//csv_real(bump%half_bump)//','//csv_real(bump%coarse_estimate)//','// &
            csv_real(bump%coarse_se)//','//csv_real(bump%step_change)//','//csv_real(bump%step_change_se)
    end subroutine print_bump

    function arg(i) result(s)
        integer, intent(in) :: i
        character(:), allocatable :: s
        integer :: len_arg,st
        s='-'
        if (i>command_argument_count()) return
        call get_command_argument(i,length=len_arg,status=st)
        if (st/=0 .or. len_arg==0) call fail('Missing command argument '//itoa(i))
        deallocate(s)
        allocate(character(len_arg)::s)
        call get_command_argument(i,value=s,status=st)
        if (st/=0) call fail('Cannot read command argument '//itoa(i))
    end function arg

    subroutine fail(message,src)
        character(*), intent(in) :: message
        type(csv_input), optional, intent(in) :: src
        if (present(src)) then
            write(error_unit,'(a)') src%path//':'//itoa(src%line)//': '//message
        else
            write(error_unit,'(a)') message
        end if
        stop 2
    end subroutine fail

    subroutine begin(src,filename,header,alternate,used_alternate)
        type(csv_input), intent(out) :: src
        character(*), intent(in) :: filename,header
        character(*), optional, intent(in) :: alternate
        logical, optional, intent(out) :: used_alternate
        character(2049) :: row
        integer :: st
        src%path=filename
        open(newunit=src%unit,file=filename,status='old',action='read',iostat=st)
        if (st/=0) call fail('Cannot open '//filename)
        src%line=1
        call read_record(src%unit,row,st)
        if (st==record_too_long) call fail('Record exceeds 2048 characters',src)
        if (st/=0) call fail('Cannot read CSV header',src)
        if (row(:3)==achar(239)//achar(187)//achar(191)) row=row(4:)
        if (present(used_alternate)) used_alternate=.false.
        if (trim(row)==header) return
        if (present(alternate)) then
            if (trim(row)==alternate) then
                if (present(used_alternate)) used_alternate=.true.
                return
            end if
            call fail('Expected header: '//header//' or '//alternate,src)
        end if
        call fail('Expected header: '//header,src)
    end subroutine begin

    logical function next(src,f) result(found)
        type(csv_input), intent(inout) :: src
        character(*), intent(out) :: f(:)
        character(2049) :: row
        integer :: st
        logical :: ok
        found=.false.
        do
            call read_record(src%unit,row,st)
            if (st==iostat_end) return
            src%line=src%line+1
            if (st==record_too_long) call fail('Record exceeds 2048 characters',src)
            if (st/=0) call fail('Cannot read CSV row',src)
            if (len_trim(row)==0) cycle
            call split_fields(trim(row),f,ok)
            if (.not. ok) call fail('Wrong number of fields or field exceeds 64 characters',src)
            found=.true.
            return
        end do
    end function next

    pure function itoa(i) result(s)
        integer, intent(in) :: i
        character(:), allocatable :: s
        character(32) :: b
        write(b,'(i0)') i
        s=trim(b)
    end function itoa

    real(dp) function number(f,label,src) result(x)
        character(*), intent(in) :: f,label
        type(csv_input), intent(in) :: src
        logical :: ok
        call parse_real(f,x,ok)
        if (.not. ok) call fail('Invalid number for '//label//': '//trim(f),src)
    end function number

    integer function integer_field(f,label,lo,hi,src) result(x)
        character(*), intent(in) :: f,label
        integer, intent(in) :: lo,hi
        type(csv_input), intent(in) :: src
        real(dp) :: val
        val=number(f,label,src)
        if (val<lo .or. val>hi) call fail(label//' outside supported range',src)
        x=int(val)
        if (x/=val) call fail(label//' must be an integer',src)
    end function integer_field

    integer function date_field(f,label,src) result(x)
        character(*), intent(in) :: f,label
        type(csv_input), intent(in) :: src
        x=iso_day(f)
        if (x==0) call fail('Invalid '//label//' (expected YYYY-MM-DD): '//trim(f),src)
    end function date_field

    logical function pre_cash(f,src) result(pre)
        character(*), intent(in) :: f
        type(csv_input), intent(in) :: src
        pre=.false.
        select case(f)
        case('PRE','pre')
            pre=.true.
        case('POST','post')
        case default
            call fail('Cash convention must be PRE or POST',src)
        end select
    end function pre_cash

    integer function scenario_index(f,src) result(idx)
        character(*), intent(in) :: f
        type(csv_input), intent(in) :: src
        idx=findloc(scenario_id(:ns),f,dim=1)
        if (idx==0) call fail('Unknown scenario: '//trim(f),src)
    end function scenario_index

    subroutine build_curve(kind,idx,curve)
        integer, intent(in) :: kind,idx
        type(discount_curve), intent(out) :: curve
        integer :: parent,nf,status
        real(dp) :: bump
        parent=idx
        if (pillars(kind,idx)%n==0) parent=1
        nf=pillars(kind,parent)%n
        bump=shock(kind,idx)
        if (nf==0) then
            call make_discount_curve(asof,[last],[exp(-(m(kind+1)+bump)*actual_365_fixed(asof,last))],curve,status)
        else
            associate(days=>pillars(kind,parent)%days(:nf),factors=>pillars(kind,parent)%factors(:nf))
                call make_discount_curve(asof,days,factors*exp(-bump*actual_365_fixed(asof,days)),curve,status)
            end associate
        end if
        if (status/=qf_ok) call fail('Could not construct curve for '//trim(scenario_id(idx)))
    end subroutine build_curve
end program hybrid_hw_scenario_csv
