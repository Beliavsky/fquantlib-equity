program heston_fd_vanilla
    use, intrinsic :: iso_fortran_env, only: input_unit,iostat_end
    use qf_equity, only: dp,qf_ok
    use qf_dates, only: iso_day,invalid_date,actual_365_fixed
    use qf_discount, only: discount_curve,forward_path,discount_forward_path,curve_status_name
    use qf_curve_csv, only: load_discount_curve_csv
    use qf_heston, only: heston_parameters
    use qf_bates_fd, only: bates_jumps,bates_fd_price
    use qf_heston_fd, only: heston_fd_price,heston_fd_result,cash_dividends,make_cash_dividends
    use qf_exercise, only: exercise_schedule,make_exercise_schedule,max_exercise_dates
    implicit none
    type(heston_parameters) :: model
    type(heston_fd_result) :: out
    real(dp) :: spot,strike,t,r,q
    integer :: ios,nx,nv,nt,side,american
    character(1024) :: line
    character(4096) :: arg
    character(64) :: expiry_field
    character(:), allocatable :: curve_file,yield_file,message
    character(*), parameter :: date_prefix='--valuation-date=', rate_prefix='--curve=', yield_prefix='--dividend-curve='
    type(discount_curve) :: curve,yield_curve
    type(forward_path), allocatable :: rate_path,yield_path
    integer :: asof,expiry
    logical :: extrapolate,yield_extrapolate
    type(cash_dividends) :: schedule
    real(dp) :: event_times(256),event_amounts(256)
    type(exercise_schedule) :: decisions
    real(dp) :: exercise_times(max_exercise_dates)
    character(64) :: discard(20)
    integer :: n,i,istat,jq,ne,nfields
    logical :: with_cash,with_bates,with_greeks,with_vega
    type(bates_jumps) :: jumps
    with_cash = .false.
    with_bates = .false.
    with_greeks = .false.
    with_vega = .false.
    extrapolate = .false.
    yield_extrapolate = .false.
    asof = invalid_date
    do i=1,command_argument_count()
        call get_command_argument(i,arg,status=ios)
        if (ios /= 0) error stop 'Unreadable or overlong CLI argument'
        select case (arg)
        case ('--cash')
            if (with_cash) error stop 'Duplicate --cash'
            with_cash = .true.
        case ('--bates')
            if (with_bates) error stop 'Duplicate --bates'
            with_bates = .true.
        case ('--initial-vega')
            if (with_vega) error stop 'Duplicate --initial-vega'
            with_vega = .true.
        case ('--greeks')
            if (with_greeks) error stop 'Duplicate --greeks'
            with_greeks = .true.
        case ('--extrapolate')
            extrapolate = .true.
        case ('--dividend-extrapolate')
            yield_extrapolate = .true.
        case default
            if (index(arg,date_prefix) == 1) then
                if (asof /= invalid_date) error stop 'Duplicate --valuation-date'
                asof = iso_day(trim(arg(len(date_prefix)+1:)))
                if (asof == invalid_date) error stop 'Expected --valuation-date=YYYY-MM-DD'
            else if (index(arg,rate_prefix) == 1) then
                if (allocated(curve_file)) error stop 'Duplicate --curve'
                curve_file = trim(arg(len(rate_prefix)+1:))
            else if (index(arg,yield_prefix) == 1) then
                if (allocated(yield_file)) error stop 'Duplicate --dividend-curve'
                yield_file = trim(arg(len(yield_prefix)+1:))
            else
                error stop 'Unknown argument; see docs/STOCHASTIC_VOL_CURVES.md'
            end if
        end select
    end do
    if (asof == invalid_date .and. (allocated(curve_file) .or. allocated(yield_file))) &
        error stop 'A curve requires --valuation-date=YYYY-MM-DD'
    if (extrapolate .and. .not. allocated(curve_file)) error stop '--extrapolate requires --curve'
    if (yield_extrapolate .and. .not. allocated(yield_file)) error stop '--dividend-extrapolate requires --dividend-curve'
    if (allocated(curve_file)) then
        call load_discount_curve_csv(curve_file,asof,extrapolate,curve,message)
        if (len(message) > 0) error stop message
        allocate(rate_path)
    end if
    if (allocated(yield_file)) then
        call load_discount_curve_csv(yield_file,asof,yield_extrapolate,yield_curve,message)
        if (len(message) > 0) error stop message
        allocate(yield_path)
    end if
    if (with_greeks .and. with_vega) then
        print '(a)', 'price,status,spot_min,spot_max,variance_max,delta,gamma,greeks_status,initial_vega,initial_vega_status'
    else if (with_vega) then
        print '(a)', 'price,status,spot_min,spot_max,variance_max,initial_vega,initial_vega_status'
    else if (with_greeks) then
        print '(a)', 'price,status,spot_min,spot_max,variance_max,delta,gamma,greeks_status'
    else
        print '(a)', 'price,status,spot_min,spot_max,variance_max'
    end if
    do
        read(input_unit,'(a)',iostat=ios) line
        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'Could not read input'
        if (len_trim(line) == 0 .or. line(1:1) == '#') cycle
        side=0
        american=-1
        spot=0
        strike=0
        t=-1
        expiry_field=''
        r=1
        q=1
        model=heston_parameters(-1._dp,-1._dp,-1._dp,-1._dp,2._dp)
        nx=0
        nv=0
        nt=0
        n=-1
        jq=0
        jumps=bates_jumps(-1._dp,0._dp,-1._dp)
        if (with_cash .and. with_bates) then
            read(line,*,iostat=ios) side,american,spot,strike,expiry_field,r,q,model%v0,model%kappa,model%theta, &
                model%sigma,model%rho,nx,nv,nt,jumps%intensity,jumps%log_mean,jumps%log_stddev,jq,n
        else if (with_bates) then
            read(line,*,iostat=ios) side,american,spot,strike,expiry_field,r,q,model%v0,model%kappa,model%theta, &
                model%sigma,model%rho,nx,nv,nt,jumps%intensity,jumps%log_mean,jumps%log_stddev,jq
        else if (with_cash) then
            read(line,*,iostat=ios) side,american,spot,strike,expiry_field,r,q,model%v0,model%kappa,model%theta, &
                model%sigma,model%rho,nx,nv,nt,n
        else
            read(line,*,iostat=ios) side,american,spot,strike,expiry_field,r,q,model%v0,model%kappa,model%theta, &
                model%sigma,model%rho,nx,nv,nt
        end if
        if (ios /= 0) error stop 'Expected side american spot strike T-or-expiry r q v0 kappa theta sigma rho nx nv nt'
        if (asof == invalid_date) then
            read(expiry_field,*,iostat=ios) t
            if (ios /= 0) error stop 'Expected maturity in years'
        else
            expiry = iso_day(trim(expiry_field))
            if (expiry == invalid_date .or. expiry < asof) error stop 'Invalid expiry date'
            t = actual_365_fixed(asof,expiry)
            if (allocated(rate_path)) then
                call discount_forward_path(curve,expiry,rate_path,istat)
                if (istat /= qf_ok) error stop 'Rate curve: '//curve_status_name(istat)
            end if
            if (allocated(yield_path)) then
                call discount_forward_path(yield_curve,expiry,yield_path,istat)
                if (istat /= qf_ok) error stop 'Dividend curve: '//curve_status_name(istat)
            end if
        end if
        if (american < 0 .or. american > 3) error stop 'Use 0 European, 1 American, 2 scheduled post-drop, 3 scheduled pre-drop'
        ne=0
        if (american>=2) then
            nfields=15
            if (with_bates) nfields=nfields+4
            if (with_cash) nfields=nfields+1
            ne=-1
            read(line,*,iostat=ios) discard(:nfields),ne
            if (ios/=0 .or. ne<0 .or. ne>max_exercise_dates) error stop 'Invalid exercise count'
        end if
        if (with_cash) then
            if (n < 0 .or. n > size(event_times)) error stop 'Invalid cash schedule length'
            do i=1,n
                event_times(i)=-1
                event_amounts(i)=-1
                read(input_unit,*,iostat=ios) event_times(i),event_amounts(i)
                if (ios /= 0) error stop 'Expected dividend time and amount'
            end do
            call make_cash_dividends(event_times(:n),event_amounts(:n),schedule,istat)
            if (istat /= qf_ok) error stop 'Invalid cash schedule'
        end if
        if (american>=2) then
            do i=1,ne
                exercise_times(i)=-1
                read(input_unit,*,iostat=ios) exercise_times(i)
                if (ios/=0) error stop 'Missing exercise time'
            end do
            call make_exercise_schedule(exercise_times(:ne),decisions,istat)
            if (istat /= qf_ok) error stop 'Invalid exercise schedule'
        end if
        if (with_cash) then
            out=price_contract(schedule)
        else
            out=price_contract()
        end if
        if (with_greeks .and. with_vega) then
            print '(es24.16e3,a,i0,5(a,es24.16e3),a,i0,a,es24.16e3,a,i0)',out%price,',',out%status,',', &
                out%spot_min,',',out%spot_max,',',out%variance_max,',',out%delta,',',out%gamma,',',out%greeks_status, &
                ',',out%initial_vega,',',out%initial_vega_status
        else if (with_vega) then
            print '(es24.16e3,a,i0,4(a,es24.16e3),a,i0)',out%price,',',out%status,',',out%spot_min,',',out%spot_max, &
                ',',out%variance_max,',',out%initial_vega,',',out%initial_vega_status
        else if (with_greeks) then
            print '(es24.16e3,a,i0,5(a,es24.16e3),a,i0)',out%price,',',out%status,',',out%spot_min,',',out%spot_max, &
                ',',out%variance_max,',',out%delta,',',out%gamma,',',out%greeks_status
        else
            print '(es24.16e3,a,i0,3(a,es24.16e3))',out%price,',',out%status,',',out%spot_min,',',out%spot_max, &
                ',',out%variance_max
        end if
    end do
contains
    function price_contract(dividends) result(value)
        type(cash_dividends), intent(in), optional :: dividends
        type(heston_fd_result) :: value
        if (with_bates) then
            if (american>=2) then
                value=bates_fd_price(side,spot,strike,t,r,q,model,jumps,spot_steps=nx,variance_steps=nv, &
                         time_steps=nt,dividends=dividends,jump_order=jq,exercise=decisions, &
                         exercise_before_cash=american==3,rate_path=rate_path,yield_path=yield_path)
            else
                value=bates_fd_price(side,spot,strike,t,r,q,model,jumps,american==1,nx,nv,nt, &
                                     dividends=dividends,jump_order=jq,rate_path=rate_path,yield_path=yield_path)
            end if
        else
            if (american>=2) then
                value=heston_fd_price(side,spot,strike,t,r,q,model,spot_steps=nx,variance_steps=nv, &
                         time_steps=nt,dividends=dividends,exercise=decisions, &
                         exercise_before_cash=american==3,rate_path=rate_path,yield_path=yield_path)
            else
                value=heston_fd_price(side,spot,strike,t,r,q,model,american==1,nx,nv,nt, &
                                      dividends=dividends,rate_path=rate_path,yield_path=yield_path)
            end if
        end if
    end function price_contract
end program heston_fd_vanilla
