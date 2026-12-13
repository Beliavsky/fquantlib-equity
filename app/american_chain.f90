program american_chain
    use iso_fortran_env, only: error_unit, iostat_end
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_cash, only: cash_dividends,make_cash_dividends,max_cash_events,cash_event_grid
    use qf_fd, only: fd_max_space,fd_max_time
    use qf_fd_iv, only: fd_iv_result,fd_implied_vol,fd_iv_status_name
    use qf_fd_refine, only: fd_iv_grid_result,fd_iv_grid_check,grid_check_status_name
    use qf_fd_quotes, only: fd_bid_ask_result,fd_quote_iv_triplet,bid_ask_status_name
    use qf_exercise, only: exercise_schedule,make_business_day_exercise
    use qf_variance_clock, only: variance_path,make_day_variance_clock
    use qf_dates, only: iso_day,actual_365_fixed,invalid_date
    use qf_dated_cash, only: make_dated_cash_dividends,dated_cash_on_valuation,dated_cash_on_expiry
    use qf_discount, only: discount_curve,discount_point,discount_at,forward_path,discount_forward_path,curve_status_name
    use qf_curve_csv, only: load_discount_curve_csv
    use qf_chain_text, only: read_record,split_fields,parse_real,valid_id,csv_real,record_too_long
    use qf_chain_qdfp, only: chain_qdfp_quotes
    use qf_qdfp_iv, only: qdfp_iv_result
    implicit none

    type :: entry
        character(256) :: name = ''
        integer :: n = 0
        real(dp) :: times(max_cash_events) = 0, cash(max_cash_events) = 0
        integer :: ex_dates(max_cash_events) = invalid_date
        type(cash_dividends) :: schedule
    end type entry
    type(entry), allocatable :: catalog(:)
    type(cash_dividends) :: empty_schedule
    type(discount_curve) :: curve,dividend_curve
    character(*), parameter :: base_header = 'id,exercise,side,spot,strike,'
    character(*), parameter :: valuation_prefix = '--valuation-date='
    character(*), parameter :: closed_prefix = '--closed-dates='
    character(*), parameter :: weight_prefix = '--closed-variance-weight='
    character(*), parameter :: curve_prefix = '--curve='
    character(*), parameter :: dividend_prefix = '--dividend-curve='
    character(*), parameter :: output_header = &
        'line,id,status,mid,half_spread,implied_vol,vega,reprice_error,vol_uncertainty,zero_vol_price,cap_price,evaluations'
    character(*), parameter :: refine_header = &
        ",grid_status,fine_status,fine_implied_vol,grid_iv_shift,grid_price_shift,fine_evaluations"
    character(*), parameter :: bid_ask_header = &
        ',bid_status,bid_iv,ask_status,ask_iv,iv_band_status,iv_band_width,bid_ask_evaluations'
    character(*), parameter :: engine_header=',iv_engine,iv_engine_reason,iv_num_lo,iv_num_hi'
    character(*), parameter :: endpoint_header=',bid_iv_num_lo,bid_iv_num_hi,ask_iv_num_lo,ask_iv_num_hi,iv_num_band_status'
    character(4097) :: line
    character(:), allocatable :: chain_path,schedule_path,header,flag,curve_path,curve_error,dividend_path
    character(:), allocatable :: closed_path
    integer, allocatable :: closed_days(:)
    real(dp) :: closed_weight
    logical :: daily,include_today,clock_mode,keep_total,valid_weight
    integer :: chain_unit,ios,row,space_steps,time_steps,n_schedules,nargs,valuation_day
    logical :: refine,bid_ask,concentrated,curve_mode,extrapolate,dividend_mode,dividend_extrapolate

    logical :: qdfp_mode,engine_seen

    nargs = command_argument_count()
    qdfp_mode=.false.
    engine_seen=.false.
    daily=.false.
    include_today=.false.
    clock_mode=.false.
    keep_total=.false.
    refine = .false.
    bid_ask = .false.
    concentrated = .false.
    valuation_day = invalid_date
    extrapolate = .false.
    dividend_extrapolate = .false.
    do while (nargs >= 3)
        flag = argument(nargs)
        select case(flag)
        case('--engine=fd','--engine=qdfp')
            if (engine_seen) call die('duplicate --engine flag')
            engine_seen=.true.
            qdfp_mode=flag=='--engine=qdfp'
        case('--daily-exercise')
            if (daily) call die('duplicate --daily-exercise flag')
            daily=.true.
        case('--include-valuation-exercise')
            if (include_today) call die('duplicate --include-valuation-exercise flag')
            include_today=.true.
        case('--keep-total-variance')
            if (keep_total) call die('duplicate --keep-total-variance flag')
            keep_total=.true.
        case('--refine')
            if (refine) call die('duplicate --refine flag')
            refine = .true.
        case('--bid-ask')
            if (bid_ask) call die('duplicate --bid-ask flag')
            bid_ask = .true.
        case('--concentrated')
            if (concentrated) call die('duplicate --concentrated flag')
            concentrated = .true.
        case('--dividend-extrapolate')
            if (dividend_extrapolate) call die('duplicate --dividend-extrapolate flag')
            dividend_extrapolate = .true.
        case('--extrapolate')
            if (extrapolate) call die('duplicate --extrapolate flag')
            extrapolate = .true.
        case default
            if (index(flag,'--engine=') == 1) then
                call die('--engine must be fd or qdfp')
            else if (index(flag,valuation_prefix) == 1) then
                if (valuation_day /= invalid_date) call die('duplicate --valuation-date flag')
                valuation_day = iso_day(flag(len(valuation_prefix)+1:))
                if (valuation_day == invalid_date) call die('--valuation-date requires a valid YYYY-MM-DD date')
            else if (index(flag,closed_prefix)==1) then
                if (allocated(closed_path)) call die('duplicate --closed-dates flag')
                closed_path=flag(len(closed_prefix)+1:)
                if (len_trim(closed_path)==0) call die('--closed-dates requires a CSV file path')
            else if (index(flag,weight_prefix)==1) then
                if (clock_mode) call die('duplicate --closed-variance-weight flag')
                call parse_real(flag(len(weight_prefix)+1:),closed_weight,valid_weight)
                if (.not. valid_weight) call die('invalid closed-day variance weight')
                if (closed_weight<1.e-6_dp .or. closed_weight>1) call die('closed-day variance weight must be in [1e-6,1]')
                clock_mode=.true.
            else if (index(flag,curve_prefix) == 1) then
                if (allocated(curve_path)) call die('duplicate --curve flag')
                curve_path = flag(len(curve_prefix)+1:)
                if (len_trim(curve_path) == 0) call die('--curve requires a CSV file path')
            else if (index(flag,dividend_prefix) == 1) then
                if (allocated(dividend_path)) call die('duplicate --dividend-curve flag')
                dividend_path = flag(len(dividend_prefix)+1:)
                if (len_trim(dividend_path) == 0) call die('--dividend-curve requires a CSV file path')
            else
                exit
            end if
        end select
        nargs = nargs-1
    end do
    if (nargs /= 2 .and. nargs /= 4) then
        call die('Usage: american_chain CHAIN.csv DIVIDENDS.csv|- [SPACE_STEPS TIME_STEPS] '// &
            '[--valuation-date=YYYY-MM-DD] [--curve=FILE] [--extrapolate] '// &
            '[--dividend-curve=FILE] [--dividend-extrapolate] [--refine] [--bid-ask] [--concentrated] '// &
            '[--daily-exercise] [--include-valuation-exercise] [--closed-dates=FILE] '// &
            '[--closed-variance-weight=WEIGHT] [--keep-total-variance] [--engine=fd|qdfp]')
    end if
    if ((daily .or. clock_mode) .and. valuation_day==invalid_date) &
        call die('exercise or variance calendars require a valuation date')
    if (include_today .and. .not. daily) call die('--include-valuation-exercise requires --daily-exercise')
    if (keep_total .and. .not. clock_mode) call die('--keep-total-variance requires --closed-variance-weight')
    if (allocated(closed_path) .and. .not. (daily .or. clock_mode)) &
        call die('--closed-dates requires an exercise or variance calendar')
    allocate(closed_days(0))
    if (allocated(closed_path)) call load_closed_days()
    curve_mode = allocated(curve_path)
    dividend_mode = allocated(dividend_path)
    if (dividend_mode .and. valuation_day == invalid_date) call die('--dividend-curve requires --valuation-date=YYYY-MM-DD')
    if (dividend_extrapolate .and. .not. dividend_mode) call die('--dividend-extrapolate requires --dividend-curve=FILE')
    if (curve_mode .and. valuation_day == invalid_date) call die('--curve requires --valuation-date=YYYY-MM-DD')
    if (extrapolate .and. .not. curve_mode) call die('--extrapolate requires --curve=FILE')
    chain_path = argument(1)
    schedule_path = argument(2)
    space_steps = 320
    time_steps = 480
    if (nargs == 4) then
        space_steps = step_count(argument(3),16,fd_max_space)
        time_steps = step_count(argument(4),1,fd_max_time)
        if (mod(space_steps,2) /= 0) call die('SPACE_STEPS must be even')
    end if
    if (refine) then
        if (space_steps > fd_max_space/2 .or. time_steps > fd_max_time/2) then
            call die('--refine requires SPACE_STEPS <= 2048 and TIME_STEPS <= 8192')
        end if
    end if
    if (curve_mode) then
        call load_discount_curve_csv(curve_path,valuation_day,extrapolate,curve,curve_error)
        if (len(curve_error) /= 0) call die(curve_error)
    end if
    if (dividend_mode) then
        call load_discount_curve_csv(dividend_path,valuation_day,dividend_extrapolate,dividend_curve,curve_error)
        if (len(curve_error) /= 0) call die(curve_error)
    end if
    call make_cash_dividends([real(dp)::],[real(dp)::],empty_schedule,ios)
    n_schedules = 0
    allocate(catalog(8))
    if (schedule_path /= '-') call load_schedules()
    call open_input(chain_path,chain_unit)
    header = base_header//trim(merge('years, ','expiry,',valuation_day == invalid_date))
    if (.not. curve_mode) header = header//'rate,'
    if (.not. dividend_mode) header = header//'dividend_yield,'
    call require_header(chain_unit,header//'bid,ask,schedule',chain_path)
    header = output_header
    if (refine) header = header//refine_header
    if (bid_ask) header = header//bid_ask_header
    if (qdfp_mode) then
        header=header//engine_header
        if (bid_ask) header=header//endpoint_header
    end if
    print '(a)', header
    row = 1
    do
        call read_record(chain_unit,line,ios)
        if (ios == iostat_end) exit
        row = row+1
        if (ios == record_too_long) then
            call reject(row,'','bad_csv')
            cycle
        end if
        if (ios /= 0) call die(chain_path//': error reading CSV record')
        if (len_trim(line) /= 0) call price_row(trim(line),row)
    end do
    close(chain_unit)
contains
    subroutine die(message)
        character(*), intent(in) :: message
        write(error_unit,'(a)') message
        stop 2
    end subroutine die

    function argument(i) result(value)
        integer, intent(in) :: i
        character(:), allocatable :: value
        integer :: n, status
        call get_command_argument(i,length=n,status=status)
        if (status /= 0 .or. n == 0) call die('could not read a command argument')
        allocate(character(n)::value)
        call get_command_argument(i,value=value,status=status)
        if (status /= 0) call die('could not read a command argument')
    end function argument

    integer function step_count(arg,lower,upper) result(n)
        character(*), intent(in) :: arg
        integer, intent(in) :: lower,upper
        integer :: status
        if (verify(arg,'0123456789') /= 0) call die('grid steps must be positive integers')
        read(arg,*,iostat=status) n
        if (status /= 0) call die('invalid grid size')
        if (n < lower .or. n > upper) call die('grid size outside supported limits')
    end function step_count

    subroutine open_input(path,unit)
        character(*), intent(in) :: path
        integer, intent(out) :: unit
        character(512) :: msg
        integer :: status
        open(newunit=unit,file=path,action='read',status='old',iostat=status,iomsg=msg)
        if (status /= 0) call die(path//': '//trim(msg))
    end subroutine open_input

    subroutine require_header(unit,expected,path)
        integer, intent(in) :: unit
        character(*), intent(in) :: expected,path
        character(4097) :: header
        integer :: status
        call read_record(unit,header,status)
        if (status /= 0) call die(path//': cannot read CSV header')
        ! Accept UTF-8 BOM on the header that spreadsheet exports may add.
        if (header(:3) == achar(239)//achar(187)//achar(191)) header = header(4:)
        if (header /= expected) call die(path//': expected header '//expected)
    end subroutine require_header

    pure integer function lookup(name,entries) result(index)
        character(*), intent(in) :: name
        type(entry), intent(in) :: entries(:)
        integer :: i
        index = 0
        do i = 1,size(entries)
            if (entries(i)%name /= name) cycle
            index = i
            return
        end do
    end function lookup

    subroutine load_closed_days()
        integer, allocatable :: buffer(:),grown(:)
        character(4097) :: record
        integer :: u,rc,n,day
        call open_input(closed_path,u)
        call require_header(u,'date',closed_path)
        allocate(buffer(32))
        n=0
        do
            call read_record(u,record,rc)
            if (rc==iostat_end) exit
            if (rc/=0) call die(closed_path//': could not read closure date')
            if (len_trim(record)==0) cycle
            day=iso_day(record)
            if (day==invalid_date) call die(closed_path//': closure dates must be YYYY-MM-DD')
            if (n>0) then
                if (day<=buffer(n)) call die(closed_path//': closure dates must strictly increase')
            end if
            if (n==size(buffer)) then
                if (n>huge(n)/2) call die('closure calendar too large')
                allocate(grown(2*n))
                grown(:n)=buffer
                call move_alloc(grown,buffer)
            end if
            n=n+1
            buffer(n)=day
        end do
        close(u)
        closed_days=buffer(:n)
    end subroutine load_closed_days

    subroutine load_schedules()
        type(entry), allocatable :: grown(:)
        character(4097) :: record
        character(256) :: fields(3)
        character(32) :: number
        real(dp) :: years,amount
        integer :: unit,status,lineno,index,n,j,ex_date
        logical :: ok
        call open_input(schedule_path,unit)
        if (valuation_day == invalid_date) then
            call require_header(unit,'schedule,years,cash',schedule_path)
        else
            call require_header(unit,'schedule,ex_date,cash',schedule_path)
        end if
        lineno = 1
        do
            call read_record(unit,record,status)
            if (status == iostat_end) exit
            lineno = lineno+1
            write(number,'(i0)') lineno
            if (status /= 0) call schedule_error('could not read record',number)
            if (len_trim(record) == 0) cycle
            call split_fields(trim(record),fields,ok)
            if (.not. ok) call schedule_error('bad CSV record',number)
            if (.not. valid_id(fields(1)) .or. fields(1) == '-') call schedule_error('invalid name',number)
            years = 0
            ex_date = invalid_date
            if (valuation_day == invalid_date) then
                call parse_real(fields(2),years,ok)
                if (.not. ok .or. years <= 0 .or. years > 1.e6_dp) call schedule_error('invalid ex-date',number)
            else
                ex_date = iso_day(fields(2))
                if (ex_date == invalid_date) call schedule_error('invalid ex-date; expected YYYY-MM-DD',number)
            end if
            call parse_real(fields(3),amount,ok)
            if (.not. ok .or. amount < 0 .or. amount > 1.e100_dp) call schedule_error('invalid cash amount',number)
            index = lookup(fields(1),catalog(:n_schedules))
            if (index == 0) then
                if (n_schedules == size(catalog)) then
                    allocate(grown(2*n_schedules))
                    grown(:n_schedules) = catalog
                    call move_alloc(grown,catalog)
                end if
                n_schedules = n_schedules+1
                index = n_schedules
                catalog(index)%name = fields(1)
            end if
            n = catalog(index)%n
            if (n == max_cash_events) call schedule_error('too many cash events',number)
            if (n > 0) then
                if (valuation_day == invalid_date) then
                    ok = years > catalog(index)%times(n)
                else
                    ok = ex_date > catalog(index)%ex_dates(n)
                end if
                if (.not. ok) call schedule_error('ex-dates must strictly increase',number)
            end if
            catalog(index)%n = n+1
            catalog(index)%times(n+1) = years
            catalog(index)%ex_dates(n+1) = ex_date
            catalog(index)%cash(n+1) = amount
        end do
        close(unit)
        if (valuation_day /= invalid_date) return
        do j = 1,n_schedules
            n = catalog(j)%n
            call make_cash_dividends(catalog(j)%times(:n),catalog(j)%cash(:n),catalog(j)%schedule,status)
            if (status /= qf_ok) call die(schedule_path//': invalid schedule '//trim(catalog(j)%name))
        end do
    end subroutine load_schedules

    subroutine schedule_error(message,number)
        character(*), intent(in) :: message,number
        call die(schedule_path//':'//trim(number)//': '//message)
    end subroutine schedule_error

    subroutine reject(lineno,id,status)
        integer, intent(in) :: lineno
        character(*), intent(in) :: id,status
        character(:), allocatable :: missing
        missing = repeat(',',9)
        if (refine) missing = missing//repeat(',',6)
        if (bid_ask) missing = missing//repeat(',',7)
        if (qdfp_mode) then
            missing=missing//repeat(',',4)
            if (bid_ask) missing=missing//repeat(',',5)
        end if
        print '(i0,5a)', lineno,',',trim(id),',',status,missing
    end subroutine reject

    subroutine price_row(record,lineno)
        character(*), intent(in) :: record
        integer, intent(in) :: lineno
        character(256) :: fields(11),input(11)
        real(dp) :: v(7)
        integer :: side,j,index,expiry,n,status,columns,next
        type(cash_dividends) :: dated_schedule
        logical :: american,ok

        columns = 11
        if (curve_mode) columns = columns-1
        if (dividend_mode) columns = columns-1
        call split_fields(record,input(:columns),ok)
        if (.not. ok) then
            call reject(lineno,'','bad_csv')
            return
        end if
        fields(:6) = input(:6)
        next = 7
        fields(7:8) = '0'
        if (.not. curve_mode) then
            fields(7) = input(next)
            next = next+1
        end if
        if (.not. dividend_mode) then
            fields(8) = input(next)
            next = next+1
        end if
        fields(9:) = input(next:columns)
        if (.not. valid_id(fields(1))) then
            call reject(lineno,'','bad_csv')
            return
        end if
        select case(fields(2))
        case('A','a')
            american = .true.
        case('E','e')
            american = .false.
        case default
            call reject(lineno,fields(1),'bad_exercise')
            return
        end select
        select case(fields(3))
        case('C','c')
            side = qf_call
        case('P','p')
            side = qf_put
        case default
            call reject(lineno,fields(1),'bad_side')
            return
        end select
        expiry = invalid_date
        do j = 1,7
            if (j == 3 .and. valuation_day /= invalid_date) then
                expiry = iso_day(fields(j+3))
                if (expiry == invalid_date) then
                    call reject(lineno,fields(1),'bad_expiry_date')
                    return
                end if
                if (expiry < valuation_day) then
                    call reject(lineno,fields(1),'expiry_before_valuation')
                    return
                end if
                v(j) = actual_365_fixed(valuation_day,expiry)
                cycle
            end if
            call parse_real(fields(j+3),v(j),ok)
            if (ok) cycle
            if (j > 5) then
                call reject(lineno,fields(1),'bad_quote')
            else
                call reject(lineno,fields(1),'bad_market')
            end if
            return
        end do
        if (v(6) < 0 .or. v(7) < v(6) .or. v(7) > 1.e250_dp) then
            call reject(lineno,fields(1),'bad_quote')
            return
        end if
        if (fields(11) == '-') then
            call emit_result(lineno,fields(1),side,v,expiry,american,empty_schedule)
        else
            index = lookup(fields(11),catalog(:n_schedules))
            if (index == 0) then
                call reject(lineno,fields(1),'unknown_schedule')
                return
            end if
            n = catalog(index)%n
            if (valuation_day == invalid_date) then
                if (catalog(index)%times(n) >= v(3)) then
                    call reject(lineno,fields(1),'schedule_at_or_after_expiry')
                    return
                end if
                call emit_result(lineno,fields(1),side,v,expiry,american,catalog(index)%schedule)
            else
                call make_dated_cash_dividends(valuation_day,expiry,catalog(index)%ex_dates(:n), &
                    catalog(index)%cash(:n),dated_schedule,status)
                select case(status)
                case(qf_ok)
                    call emit_result(lineno,fields(1),side,v,expiry,american,dated_schedule)
                case(dated_cash_on_valuation)
                    call reject(lineno,fields(1),'dividend_on_valuation_date')
                case(dated_cash_on_expiry)
                    call reject(lineno,fields(1),'dividend_on_expiry_date')
                case default
                    call reject(lineno,fields(1),'bad_schedule')
                end select
            end if
        end if
    end subroutine price_row

    function fd_reason(american,v,schedule) result(reason)
        logical, intent(in) :: american
        real(dp), intent(in) :: v(7)
        type(cash_dividends), intent(in) :: schedule
        character(:), allocatable :: reason
        real(dp), allocatable :: tau(:),amount(:)
        integer :: status
        reason='outside_qdfp_domain'
        if (v(3)<=0.or.v(3)>100.or.minval(v(:2))<1.e-100_dp.or.maxval(v(:2))>1.e100_dp) return
        if (minval(v(:2))/maxval(v(:2))<1.e-8_dp) return
        call cash_event_grid(schedule,v(3),1._dp,tau,amount,status,include_zero=.true.)
        if (status/=qf_ok) then
            reason='cash_schedule_validation'
        else if (size(tau)>0) then
            reason='cash_schedule'
        else if (refine) then
            reason='grid_refinement'
        else if (.not.american) then
            reason='european'
        else if (curve_mode.or.dividend_mode) then
            reason='carry_curve'
        else if (daily.or.clock_mode) then
            reason='calendar'
        else if (minval(v(4:5))<0) then
            reason='signed_carry'
        else if (maxval(v(4:5))<=5) then
            if (maxval(v(4:5))*v(3)<=30) reason=''
        end if
    end function

    subroutine emit_qdfp(lineno,id,side,v)
        integer, intent(in) :: lineno,side
        character(*), intent(in) :: id
        real(dp), intent(in) :: v(7)
        type(fd_iv_result) :: fit
        type(fd_bid_ask_result) :: band
        type(qdfp_iv_result) :: box(3)
        character(:), allocatable :: base,extra
        character(32) :: row_text,count_text
        character(16) :: state
        real(dp) :: mid,half
        half=(v(7)-v(6))/2
        mid=v(6)+half
        call chain_qdfp_quotes(side,v(1),v(2),v(3),v(4),v(5),v(6),v(7),bid_ask,fit,band,box,state)
        write(row_text,'(i0)') lineno
        write(count_text,'(i0)') fit%evaluations
        base=trim(row_text)//','//trim(id)//','//fd_iv_status_name(fit%status)// &
            ','//csv_real(mid)//','//csv_real(half)//','//csv_real(fit%vol)//','//csv_real(fit%vega)// &
            ','//csv_real(fit%price_error)//','//csv_real(fit%vol_uncertainty)// &
            ','//csv_real(fit%zero_vol_price)//',,'//trim(count_text)
        extra=''
        if (bid_ask) then
            write(count_text,'(i0)') band%evaluations
            extra=','//fd_iv_status_name(band%bid%status)//','//csv_real(band%bid%vol)// &
                ','//fd_iv_status_name(band%ask%status)//','//csv_real(band%ask%vol)// &
                ','//bid_ask_status_name(band%status)//','//csv_real(band%width)//','//trim(count_text)
        end if
        extra=extra//',qdfp,eligible,'//csv_real(box(1)%vol_lo)//','//csv_real(box(1)%vol_hi)
        if (bid_ask) extra=extra//','//csv_real(box(2)%vol_lo)//','//csv_real(box(2)%vol_hi)// &
            ','//csv_real(box(3)%vol_lo)//','//csv_real(box(3)%vol_hi)//','//trim(state)
        print '(a)', base//extra
    end subroutine

    subroutine emit_result(lineno,id,side,v,expiry,american,schedule)
        integer, intent(in) :: lineno,side,expiry
        character(*), intent(in) :: id
        real(dp), intent(in) :: v(7)
        logical, intent(in) :: american
        type(cash_dividends), intent(in) :: schedule
        type(fd_iv_result) :: fit
        type(fd_iv_grid_result) :: check
        type(fd_bid_ask_result) :: band
        type(forward_path), allocatable :: path,yield_path
        type(exercise_schedule), allocatable :: exercise
        type(variance_path), allocatable :: clock
        logical, allocatable :: engine_american
        type(discount_point) :: point
        integer :: status
        real(dp) :: mid,half,r
        character(:), allocatable :: base,extra,reason
        character(32) :: row_text,count_text

        if (qdfp_mode) then
            reason=fd_reason(american,v,schedule)
            if (len(reason)==0) then
                call emit_qdfp(lineno,id,side,v)
                return
            end if
        end if
        r = v(4)
        if (curve_mode) then
            allocate(path)
            call discount_forward_path(curve,expiry,path,status)
            if (status /= qf_ok) then
                call reject(lineno,id,curve_status_name(status))
                return
            end if
            point = discount_at(curve,expiry)
            if (point%years > 0) r = point%zero_rate
        end if
        if (dividend_mode) then
            allocate(yield_path)
            call discount_forward_path(dividend_curve,expiry,yield_path,status)
            if (status /= qf_ok) then
                call reject(lineno,id,'dividend_'//curve_status_name(status))
                return
            end if
        end if
        if (daily .and. american) then
            allocate(exercise)
            call make_business_day_exercise(valuation_day,expiry,closed_days,exercise,status,include_today)
            if (status/=qf_ok) then
                call reject(lineno,id,'bad_exercise_calendar')
                return
            end if
        else
            engine_american=american
        end if
        if (clock_mode) then
            allocate(clock)
            call make_day_variance_clock(valuation_day,expiry,closed_days,closed_weight,clock,status,keep_total)
            if (status/=qf_ok) then
                call reject(lineno,id,'bad_variance_calendar')
                return
            end if
        end if
        ! An unallocated actual is absent for an optional nonallocatable dummy.
        half = (v(7)-v(6))/2
        mid = v(6)+half
        if (bid_ask) then
            call fd_quote_iv_triplet(side,v(1),v(2),v(3),r,v(5),v(6),v(7),space_steps,time_steps, &
                fit,band,engine_american,dividends=schedule,concentrated=concentrated,rate_path=path,yield_path=yield_path, &
                exercise=exercise,variance_clock=clock)
        else
            fit = fd_implied_vol(side,v(1),v(2),v(3),r,v(5),mid,space_steps,time_steps, &
                engine_american,dividends=schedule,quote_tol=half,concentrated=concentrated,rate_path=path,yield_path=yield_path, &
                exercise=exercise,variance_clock=clock)
        end if
        if (refine) then
            check = fd_iv_grid_check(side,v(1),v(2),v(3),r,v(5),mid,space_steps,time_steps, &
                engine_american,dividends=schedule,quote_tol=half,coarse_fit=fit, &
                concentrated=concentrated,rate_path=path,yield_path=yield_path,exercise=exercise,variance_clock=clock)
            write(count_text,'(i0)') check%fine%evaluations + check%price_shift_evaluations
            extra = ','//grid_check_status_name(check%status)//','//fd_iv_status_name(check%fine%status)// &
                ','//csv_real(check%fine%vol)//','//csv_real(check%iv_shift)// &
                ','//csv_real(check%price_shift)//','//trim(count_text)
        else
            extra = ''
        end if
        write(row_text,'(i0)') lineno
        write(count_text,'(i0)') fit%evaluations
        base = trim(row_text)//','//trim(id)//','//fd_iv_status_name(fit%status)// &
            ','//csv_real(mid)//','//csv_real(half)//','//csv_real(fit%vol)//','//csv_real(fit%vega)// &
            ','//csv_real(fit%price_error)//','//csv_real(fit%vol_uncertainty)// &
            ','//csv_real(fit%zero_vol_price)//','//csv_real(fit%cap_price)//','//trim(count_text)
        if (bid_ask) then
            write(count_text,'(i0)') band%evaluations
            extra = extra//','//fd_iv_status_name(band%bid%status)//','//csv_real(band%bid%vol)// &
                ','//fd_iv_status_name(band%ask%status)//','//csv_real(band%ask%vol)// &
                ','//bid_ask_status_name(band%status)//','//csv_real(band%width)//','//trim(count_text)
        end if
        if (qdfp_mode) then
            extra=extra//',fd,'//reason//',,'
            if (bid_ask) extra=extra//repeat(',',5)
        end if
        print '(a)', base//extra
    end subroutine emit_result
end program american_chain
