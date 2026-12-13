program european_parity_chain
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use iso_fortran_env, only: error_unit,iostat_end
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,qf_at_lower,iv_result,bsm_implied_vol,status_name
    use qf_dates, only: iso_day,invalid_date,actual_365_fixed
    use qf_discount, only: discount_curve,curve_status_name,discount_point,discount_at
    use qf_parity, only: parity_pair,parity_result,valid_parity_pair,fit_dated_parity,parity_status_name
    use qf_dated_call_fit, only: dated_call_fit,fit_dated_calls,prepare_dated_calls,call_fit_status_name, &
        forward_selection_name
    use qf_calendar_fit, only: calendar_fit_result,fit_calendar_prices,calendar_fit_status_name, &
        max_joint_knots,max_joint_expiries,calendar_fit_limit
    use qf_repaired_surface, only: repaired_surface,repaired_point,make_repaired_surface, &
        evaluate_repaired_surface,vol_outside_grid,repaired_interpolation_name, &
        repaired_bounds,evaluate_repaired_bounds,evaluate_calendar_repaired_bounds,repaired_bounds_status_name
    use qf_strike_coverage, only: strike_bracket,find_strike_bracket
    use qf_forward_range, only: forward_range_result,fit_forward_range,fit_forward_widening, &
        forward_range_status_name,forward_zero_infimum
    use qf_svi, only: svi_fit_result,svi_point,fit_svi_prices,evaluate_svi,svi_status_name, &
        svi_calendar_report,check_svi_calendar,svi_calendar_unavailable,svi_calendar_disjoint
    use qf_ssvi, only: ssvi_fit_result,ssvi_price,fit_ssvi_prices,evaluate_ssvi,ssvi_status_name, &
        ssvi_limit,ssvi_panel_blocked,max_ssvi_expiries,max_ssvi_knots,essvi_fit_result,fit_essvi_prices,evaluate_essvi, &
        essvi_node,interpolate_essvi_node,ssvi_parameters
    use qf_quote_surface, only: dated_quote_smile,fit_quote_smile,quote_not_inverted
    use qf_surface, only: smile_slice,variance_surface,vol_point,calendar_report,make_surface, &
        check_surface_calendar,evaluate_surface,vol_status_name
    use qf_curve_csv, only: load_discount_curve_csv
    use qf_chain_text, only: read_record,split_fields,parse_real,csv_real
    implicit none
    type :: fit_row
        type(parity_result) :: value
        type(parity_pair), allocatable :: marks(:)
        logical, allocatable :: held_out(:)
        type(svi_fit_result) :: svi
        logical :: svi_repair_failed = .false.
        type(forward_range_result), allocatable :: forward_fit
        character(10) :: date
        integer :: n
        character(:), allocatable :: low_strike,high_strike
        type(dated_quote_smile), allocatable :: smile_fit
        type(dated_call_fit), allocatable :: repair
        real(dp), allocatable :: strikes(:)
    end type fit_row
    type(fit_row), allocatable :: results(:),larger_results(:)
    type(parity_pair), allocatable :: pairs(:),larger_pairs(:)
    type(discount_curve) :: rates
    type(calendar_fit_result) :: joint
    type(ssvi_fit_result) :: ssvi
    type(essvi_fit_result) :: essvi
    type(repaired_surface) :: repaired
    integer :: repaired_status
    logical :: joint_blocked
    type(parity_pair) :: pair
    integer :: asof,day,expiry,u,ios,row,i,n,m
    real(dp) :: spot,v(5)
    character(*), parameter :: date_prefix = '--valuation-date=', spot_prefix = '--spot='
    character(*), parameter :: grid_prefix = '--grid='
    character(*), parameter :: input_header = 'expiry,exercise,strike,call_bid,call_ask,put_bid,put_ask'
    character(256) :: fields(7)
    character(4097) :: record
    character(512) :: iom
    character(10) :: label
    character(:), allocatable :: path,flag,message,grid_path
    logical :: ok,export,extrapolate,have_spot,surface_mode,repair_mode,joint_mode,forward_mode,adjust_forward,widen_mode

    logical :: svi_mode,svi_calendar_mode,ssvi_mode,essvi_mode,holdout_mode,quadratic_mode,bounds_mode,calendar_bounds_mode

    logical :: coverage_mode

    asof = invalid_date
    export = .false.
    surface_mode = .false.
    svi_mode = .false.
    ssvi_mode = .false.
    essvi_mode = .false.
    holdout_mode = .false.
    quadratic_mode = .false.
    bounds_mode = .false.
    calendar_bounds_mode = .false.
    coverage_mode = .false.
    svi_calendar_mode = .false.
    repair_mode = .false.
    joint_mode = .false.
    forward_mode = .false.
    widen_mode = .false.
    adjust_forward = .false.
    extrapolate = .false.
    have_spot = .false.
    if (command_argument_count() < 4) call usage()
    do i = 3,command_argument_count()
        flag = argument(i)
        select case(flag)
        case('--factors')
            if (export) call die('duplicate --factors')
            export = .true.
        case('--adjust-forward')
            if (adjust_forward) call die('duplicate --adjust-forward')
            adjust_forward = .true.
        case('--essvi')
            if (essvi_mode) call die('duplicate --essvi')
            essvi_mode = .true.
        case('--holdout')
            if (holdout_mode) call die('duplicate --holdout')
            holdout_mode = .true.
        case('--ssvi')
            if (ssvi_mode) call die('duplicate --ssvi')
            ssvi_mode = .true.
        case('--svi-calendar')
            if (svi_calendar_mode) call die('duplicate --svi-calendar')
            svi_calendar_mode = .true.
        case('--svi')
            if (svi_mode) call die('duplicate --svi')
            svi_mode = .true.
        case('--forward-widening')
            if (widen_mode) call die('duplicate --forward-widening')
            widen_mode = .true.
        case('--forward-range')
            if (forward_mode) call die('duplicate --forward-range')
            forward_mode = .true.
        case('--strike-coverage')
            if (coverage_mode) call die('duplicate --strike-coverage')
            coverage_mode = .true.
        case('--calendar-bounds')
            if (calendar_bounds_mode) call die('duplicate --calendar-bounds')
            calendar_bounds_mode = .true.
        case('--bounds')
            if (bounds_mode) call die('duplicate --bounds')
            bounds_mode = .true.
        case('--quadratic')
            if (quadratic_mode) call die('duplicate --quadratic')
            quadratic_mode = .true.
        case('--calendar-repair')
            if (joint_mode) call die('duplicate --calendar-repair')
            joint_mode = .true.
        case('--repair')
            if (repair_mode) call die('duplicate --repair')
            repair_mode = .true.
        case('--surface')
            if (surface_mode) call die('duplicate --surface')
            surface_mode = .true.
        case('--extrapolate')
            if (extrapolate) call die('duplicate --extrapolate')
            extrapolate = .true.
        case default
            if (index(flag,date_prefix) == 1) then
                if (asof /= invalid_date) call die('duplicate --valuation-date')
                asof = iso_day(flag(len(date_prefix)+1:))
                if (asof == invalid_date) call die('expected YYYY-MM-DD valuation date')
            else if (index(flag,spot_prefix) == 1) then
                if (have_spot) call die('duplicate --spot')
                call parse_real(flag(len(spot_prefix)+1:),spot,ok)
                if (.not. ok .or. spot < 1.e-100_dp .or. spot > 1.e100_dp) call die('invalid --spot')
                have_spot = .true.
            else if (index(flag,grid_prefix) == 1) then
                if (allocated(grid_path)) call die('duplicate --grid')
                grid_path = flag(len(grid_prefix)+1:)
                if (len_trim(grid_path) == 0) call die('--grid requires a CSV path')
            else
                call usage()
            end if
        end select
    end do
    if (asof == invalid_date .or. .not. have_spot) call usage()
    if (export .and. surface_mode) call die('--factors and --surface are separate output modes')
    if (joint_mode .and. (repair_mode .or. surface_mode .or. export)) call die('--calendar-repair is a separate output mode')
    if (repair_mode .and. (export .or. surface_mode)) call die('--repair is a separate output mode')
    if (forward_mode .and. (export .or. surface_mode .or. repair_mode .or. joint_mode)) &
        call die('--forward-range is a separate output mode')
    if (widen_mode .and. (export .or. surface_mode .or. repair_mode .or. joint_mode .or. forward_mode)) &
        call die('--forward-widening is a separate output mode')
    if (svi_mode .and. (export .or. surface_mode .or. repair_mode .or. joint_mode .or. forward_mode .or. widen_mode)) &
        call die('--svi is a separate output mode')
    if (svi_calendar_mode .and. (export .or. surface_mode .or. repair_mode .or. joint_mode .or. &
        forward_mode .or. widen_mode .or. svi_mode)) call die('--svi-calendar is a separate output mode')
    if (ssvi_mode .and. (export .or. surface_mode .or. repair_mode .or. joint_mode .or. forward_mode .or. &
        widen_mode .or. svi_mode .or. svi_calendar_mode)) call die('--ssvi is a separate output mode')
    if (essvi_mode .and. (export .or. surface_mode .or. repair_mode .or. joint_mode .or. forward_mode .or. &
        widen_mode .or. svi_mode .or. svi_calendar_mode .or. ssvi_mode)) call die('--essvi is a separate output mode')
    if (holdout_mode .and. .not. essvi_mode) call die('--holdout requires --essvi')
    if (coverage_mode .and. (.not. joint_mode .or. .not. allocated(grid_path))) &
        call die('--strike-coverage requires --calendar-repair --grid=FILE')
    if (calendar_bounds_mode .and. (.not. joint_mode .or. .not. allocated(grid_path))) &
        call die('--calendar-bounds requires --calendar-repair --grid=FILE')
    if (bounds_mode .and. (.not. joint_mode .or. .not. allocated(grid_path))) &
        call die('--bounds requires --calendar-repair --grid=FILE')
    if (quadratic_mode .and. (.not. joint_mode .or. .not. allocated(grid_path))) &
        call die('--quadratic requires --calendar-repair --grid=FILE')
    if (holdout_mode .and. allocated(grid_path)) call die('--holdout and --grid are separate output modes')
    if (adjust_forward .and. .not. repair_mode) call die('--adjust-forward requires --repair')
    if (allocated(grid_path) .and. .not. &
        (surface_mode .or. joint_mode .or. svi_mode .or. svi_calendar_mode .or. essvi_mode)) &
        call die('--grid requires --surface, --calendar-repair, --svi, --svi-calendar, or --essvi')
    call load_discount_curve_csv(argument(2),asof,extrapolate,rates,message)
    if (len(message) /= 0) call die(message)
    path = argument(1)
    open(newunit=u,file=path,status='old',action='read',iostat=ios,iomsg=iom)
    if (ios /= 0) call die(path//': '//trim(iom))
    call read_record(u,record,ios)
    if (ios /= 0) call die(path//': cannot read CSV header')
    if (record(:3) == achar(239)//achar(187)//achar(191)) record = record(4:)
    if (record /= input_header) call die(path//': expected header '//input_header)
    allocate(pairs(16),results(16))
    row = 1
    n = 0
    m = 0
    expiry = invalid_date
    do
        call read_record(u,record,ios)
        if (ios == iostat_end) exit
        row = row+1
        if (ios /= 0) call row_error('unreadable quote row')
        if (len_trim(record) == 0) cycle
        call split_fields(trim(record),fields,ok)
        if (.not. ok) call row_error('bad quote CSV')
        day = iso_day(fields(1))
        if (day == invalid_date) call row_error('invalid expiry date')
        if (fields(2) /= 'E' .and. fields(2) /= 'e') call row_error('only European exercise (E) is supported')
        do i = 1,size(v)
            call parse_real(fields(i+2),v(i),ok)
            if (.not. ok) call row_error('invalid quote number')
        end do
        pair = parity_pair(v(1),v(2),v(3),v(4),v(5))
        if (.not. valid_parity_pair(pair)) call row_error('invalid or crossed quote pair')
        if (day < expiry) call row_error('expiry dates must be in ascending order')
        if (day /= expiry) then
            if (n /= 0) call finish_expiry()
            expiry = day
            label = fields(1)(:10)
            n = 0
        end if
        if (n > 0) then
            if (pair%strike <= pairs(n)%strike) call row_error('strikes must strictly increase within each expiry')
        end if
        if (n == size(pairs)) then
            allocate(larger_pairs(2*n))
            larger_pairs(:n) = pairs
            call move_alloc(larger_pairs,pairs)
        end if
        n = n+1
        pairs(n) = pair
    end do
    close(u)
    if (n == 0) call die(path//': no quote pairs')
    call finish_expiry()
    if (repair_mode .or. joint_mode) then
        if (joint_mode) call build_joint_fit()
        if (joint_mode .and. allocated(grid_path)) then
            call emit_repaired_grid()
        else
            call emit_repair()
        end if
    else if (forward_mode) then
        call emit_forward_range()
    else if (widen_mode) then
        call emit_forward_widening()
    else if (essvi_mode) then
        if (allocated(grid_path)) then
            call emit_essvi_grid()
        else
            call emit_essvi()
        end if
    else if (ssvi_mode) then
        call emit_ssvi()
    else if (svi_calendar_mode) then
        if (allocated(grid_path)) then
            call emit_svi_calendar_grid()
        else
            call emit_svi_calendar()
        end if
    else if (svi_mode) then
        if (allocated(grid_path)) then
            call emit_svi_grid()
        else
            call emit_svi()
        end if
    else if (surface_mode) then
        call emit_surface()
    else if (export) then
        do i = 1,m
            if (results(i)%value%status /= qf_ok) then
                call die('cannot export dividend curve: '//results(i)%date//': '//parity_status_name(results(i)%value%status))
            end if
        end do
        print '(a)', 'date,discount'
        do i = 1,m
            print '(3a)', results(i)%date,',',csv_real(results(i)%value%dividend_factor)
        end do
    else
        print '(a)', 'expiry,pairs,status,forward,forward_lower,forward_upper,dividend_factor,zero_yield,'// &
            'pv_slack,lower_strike,upper_strike'
        do i = 1,m
            associate(r => results(i), f => results(i)%value)
                print '(2a,i0,19a)',r%date,',',r%n,',',parity_status_name(f%status),',',csv_real(f%forward), &
                    ',',csv_real(f%forward_lower),',',csv_real(f%forward_upper),',',csv_real(f%dividend_factor), &
                    ',',csv_real(f%zero_yield),',',csv_real(f%pv_slack),',',r%low_strike,',',r%high_strike
            end associate
        end do
    end if
contains
    subroutine finish_expiry()
        type(parity_result) :: fit
        type(discount_point) :: rate
        integer :: strike_index
        type(dated_call_fit) :: single
        if (m == size(results)) then
            allocate(larger_results(2*m))
            larger_results(:m) = results
            call move_alloc(larger_results,results)
        end if
        m = m+1
        if (repair_mode .or. joint_mode) then
            if (joint_mode) then
                results(m)%repair = prepare_dated_calls(spot,expiry,rates,pairs(:n))
                if (coverage_mode) then
                    single = fit_dated_calls(spot,expiry,rates,pairs(:n))
                    results(m)%svi_repair_failed = single%status /= qf_ok
                    call fit_independent_svi(single,results(m)%svi)
                end if
            else
                results(m)%repair = fit_dated_calls(spot,expiry,rates,pairs(:n),allow_forward_adjustment=adjust_forward)
            end if
            results(m)%strikes = pairs(:n)%strike
            fit = results(m)%repair%parity
        else if (essvi_mode) then
            results(m)%marks = pairs(:n)
            allocate(results(m)%held_out(n))
            results(m)%held_out = .false.
            if (holdout_mode) then
                do strike_index = 4,n-1,4
                    results(m)%held_out(strike_index) = .true.
                end do
            end if
            results(m)%repair = fit_dated_calls(spot,expiry,rates,pack(pairs(:n),.not. results(m)%held_out))
            results(m)%strikes = pairs(:n)%strike
            fit = results(m)%repair%parity
        else if (svi_mode .or. svi_calendar_mode .or. ssvi_mode) then
            results(m)%repair = fit_dated_calls(spot,expiry,rates,pairs(:n))
            results(m)%strikes = pairs(:n)%strike
            fit = results(m)%repair%parity
            call fit_independent_svi(results(m)%repair,results(m)%svi)
        else if (forward_mode .or. widen_mode) then
            results(m)%repair = fit_dated_calls(spot,expiry,rates,pairs(:n))
            fit = results(m)%repair%parity
            allocate(results(m)%forward_fit)
            rate = discount_at(rates,expiry)
            if (widen_mode .and. rate%status == qf_ok .and. expiry > asof) then
                ! A disjoint parity interval is input to this diagnostic,
                ! not a reason to stop before allowing the spreads to widen.
                results(m)%forward_fit = fit_forward_widening(rate%discount,pairs(:n))
            else if (fit%status == qf_ok) then
                results(m)%forward_fit = fit_forward_range(rate%discount,pairs(:n))
            else
                results(m)%forward_fit%status = fit%status
            end if
        else if (surface_mode) then
            results(m)%smile_fit = fit_quote_smile(spot,expiry,rates,pairs(:n))
            results(m)%strikes = pairs(:n)%strike
            fit = results(m)%smile_fit%parity
        else
            fit = fit_dated_parity(spot,expiry,rates,pairs(:n))
        end if
        results(m)%value = fit
        results(m)%date = label
        results(m)%n = n
        results(m)%low_strike = ''
        results(m)%high_strike = ''
        if (fit%lower_pair > 0) results(m)%low_strike = csv_real(pairs(fit%lower_pair)%strike)
        if (fit%upper_pair > 0) results(m)%high_strike = csv_real(pairs(fit%upper_pair)%strike)
    end subroutine finish_expiry

    pure subroutine fit_independent_svi(repair,svi)
        type(dated_call_fit), intent(in) :: repair
        type(svi_fit_result), intent(out) :: svi
        if (repair%status == qf_ok) svi = fit_svi_prices(log(repair%normalized_strike),repair%call_price/repair%prepaid)
    end subroutine fit_independent_svi

    subroutine emit_forward_range()
        integer :: j
        character(32) :: col(11)
        print '(a)','expiry,pairs,status,parity_forward_lower,parity_forward_upper,parity_midpoint,'// &
            'feasible_forward_lower,feasible_forward_upper,lower_open,midpoint_status,midpoint_min_spread_relaxation'
        do j = 1,m
            col = ''
            associate(row => results(j), fit => results(j)%forward_fit)
                col(1) = row%date
                col(2) = int_field(row%n)
                if (row%value%status /= qf_ok) then
                    col(3) = parity_status_name(row%value%status)
                else
                    col(3) = forward_range_status_name(fit%status)
                    col(10) = call_fit_status_name(row%repair%status)
                    col(11) = csv_real(row%repair%relaxation)
                end if
                col(4) = csv_real(row%value%forward_lower)
                col(5) = csv_real(row%value%forward_upper)
                col(6) = csv_real(row%value%forward)
                if (fit%status == qf_ok) then
                    col(7) = csv_real(fit%lower)
                    col(8) = csv_real(fit%upper)
                    col(9) = merge('true ','false',fit%lower == 0)
                end if
            end associate
            call emit_columns(col)
        end do
    end subroutine emit_forward_range

    subroutine emit_forward_widening()
        integer :: j
        character(32) :: col(10)
        print '(a)','expiry,pairs,status,minimum_widening,widened_forward_lower,widened_forward_upper,'// &
            'lower_open,parity_status,parity_midpoint,midpoint_min_spread_relaxation'
        do j = 1,m
            col = ''
            associate(row => results(j), fit => results(j)%forward_fit)
                col(1) = row%date
                col(2) = int_field(row%n)
                if (fit%status == row%value%status .and. row%value%status /= qf_ok) then
                    col(3) = parity_status_name(row%value%status)
                else
                    col(3) = forward_range_status_name(fit%status)
                end if
                if (fit%status == qf_ok .or. fit%status == forward_zero_infimum) col(4) = csv_real(fit%minimum_widening)
                if (fit%status == qf_ok) then
                    col(5) = csv_real(fit%lower)
                    col(6) = csv_real(fit%upper)
                    col(7) = merge('true ','false',fit%lower == 0)
                end if
                col(8) = parity_status_name(row%value%status)
                col(9) = csv_real(row%value%forward)
                col(10) = csv_real(row%repair%relaxation)
            end associate
            call emit_columns(col)
        end do
    end subroutine emit_forward_widening

    subroutine build_joint_fit()
        integer, allocatable :: counts(:)
        real(dp), allocatable :: k(:),lo(:),hi(:),mid(:),pv(:)
        integer :: j,left,right,total
        if (essvi_mode) then
            joint_blocked = any([(.not. allocated(results(j)%repair%lower),j=1,m)])
        else
            joint_blocked = any([(results(j)%repair%status /= qf_ok,j=1,m)])
        end if
        if (joint_blocked) return
        joint%relaxation = ieee_value(0._dp,ieee_quiet_nan)
        joint%iterations = 0
        joint%overlap_pairs = 0
        joint%uncovered_pairs = 0
        joint%calendar_constraints = 0
        counts = results(:m)%n
        total = sum(counts)
        if (total > max_joint_knots .or. m > max_joint_expiries) then
            joint%status = calendar_fit_limit
            return
        end if
        allocate(k(total),lo(total),hi(total),mid(total),pv(total))
        left = 1
        do j = 1,m
            right = left+counts(j)-1
            associate(fit => results(j)%repair)
                k(left:right) = fit%normalized_strike
                lo(left:right) = fit%lower/fit%prepaid
                hi(left:right) = fit%upper/fit%prepaid
                mid(left:right) = fit%mid/fit%prepaid
                pv(left:right) = fit%prepaid
            end associate
            left = right+1
        end do
        joint = fit_calendar_prices(counts,k,lo,hi,mid,pv)
        if (joint%status /= qf_ok) return
        if (allocated(grid_path)) then
            call make_repaired_surface(spot,rates,iso_day(results(:m)%date),results(:m)%value%dividend_factor, &
                counts,k,joint,repaired,repaired_status,quadratic=quadratic_mode)
            return
        end if
        left = 1
        do j = 1,m
            right = left+counts(j)-1
            associate(fit => results(j)%repair)
                fit%call_price = fit%prepaid*joint%price(left:right)
                fit%put_price = max(0._dp,fit%call_price-fit%parity_spread)
            end associate
            left = right+1
        end do
    end subroutine build_joint_fit

    subroutine emit_repair()
        integer :: j,k
        character(32) :: col(16)
        character(:), allocatable :: heading
        heading = 'expiry,strike,status,forward,call_lower,call_upper,target_call,fitted_call,fitted_put,'// &
            'min_spread_relaxation,iterations,parity_pv_slack'
        if (joint_mode) heading = heading//',overlap_pairs,uncovered_pairs,calendar_constraints'
        if (adjust_forward) heading = heading//',parity_midpoint,forward_shift,forward_selection,midpoint_min_spread_relaxation'
        print '(a)',heading
        do j = 1,m
            associate(fit => results(j)%repair)
                do k = 1,results(j)%n
                    col = ''
                    col(1) = results(j)%date
                    col(2) = csv_real(results(j)%strikes(k))
                    col(3) = call_fit_status_name(fit%status)
                    col(4) = csv_real(fit%parity%forward)
                    if (allocated(fit%lower)) then
                        col(5) = csv_real(fit%lower(k))
                        col(6) = csv_real(fit%upper(k))
                        col(7) = csv_real(fit%mid(k))
                    end if
                    if (allocated(fit%call_price)) then
                        col(8) = csv_real(fit%call_price(k))
                        col(9) = csv_real(fit%put_price(k))
                    end if
                    col(10) = csv_real(fit%relaxation)
                    col(11) = int_field(fit%iterations)
                    col(12) = csv_real(fit%parity%pv_slack)
                    if (joint_mode) then
                        if (joint_blocked) then
                            if (fit%status == qf_ok) col(3) = 'joint_fit_blocked'
                        else
                            col(3) = calendar_fit_status_name(joint%status)
                            col(10) = csv_real(joint%relaxation)
                            col(11) = int_field(joint%iterations)
                            col(13) = int_field(joint%overlap_pairs)
                            col(14) = int_field(joint%uncovered_pairs)
                            col(15) = int_field(joint%calendar_constraints)
                        end if
                        call emit_columns(col(:15))
                    else if (adjust_forward) then
                        col(13) = csv_real(fit%parity_midpoint)
                        if (fit%status == qf_ok) col(14) = csv_real(fit%parity%forward-fit%parity_midpoint)
                        col(15) = forward_selection_name(fit)
                        col(16) = csv_real(fit%midpoint_relaxation)
                        call emit_columns(col)
                    else
                        call emit_columns(col(:12))
                    end if
                end do
            end associate
        end do
    end subroutine emit_repair

    subroutine build_ssvi_fit()
        integer, allocatable :: counts(:)
        real(dp), allocatable :: k(:),target(:),pv(:)
        integer :: i,lo,hi,total
        ssvi%status = ssvi_limit
        if (m > max_ssvi_expiries) return
        counts = results(:m)%n
        if (essvi_mode) then
            do i = 1,m
                counts(i) = count(.not. results(i)%held_out)
            end do
        end if
        total = sum(counts)
        if (total > max_ssvi_knots) return
        ssvi%status = ssvi_panel_blocked
        if (any([(results(i)%repair%status /= qf_ok,i=1,m)])) return
        allocate(k(total),target(total),pv(m))
        lo = 1
        do i = 1,m
            hi = lo+counts(i)-1
            associate(fit => results(i)%repair)
                k(lo:hi) = log(fit%normalized_strike)
                target(lo:hi) = fit%call_price/fit%prepaid
                pv(i) = fit%prepaid
            end associate
            lo = hi+1
        end do
        if (essvi_mode) then
            essvi = fit_essvi_prices(counts,k,target,pv)
            ssvi%status = essvi%status
        else
            ssvi = fit_ssvi_prices(counts,k,target,pv)
        end if
    end subroutine build_ssvi_fit

    subroutine emit_essvi_grid()
        integer :: unit,number,query_day,j,l
        integer, allocatable :: days(:)
        character(10) :: date
        character(32) :: col(19)
        real(dp) :: x,grid_essvi_call
        type(repaired_point) :: benchmark
        call open_grid(unit)
        call build_ssvi_fit()
        call build_joint_fit()
        days = iso_day(results(:m)%date)
        print '(a)','date,log_moneyness,status,earlier_expiry,later_expiry,strike,forward,discount,dividend_factor,'// &
            'theta,rho,essvi_call,essvi_put,essvi_iv,repaired_status,repaired_call,repaired_put,call_difference,'// &
            'repaired_min_spread_relaxation'
        number = 1
        do while (next_grid(unit,number,date,query_day,x))
            col = ''
            col(1) = date
            col(2) = csv_real(x)
            col(3) = ssvi_status_name(ssvi%status)
            if (essvi%status == qf_ok) then
                col(3) = 'outside_grid'
                if (query_day >= days(1) .and. query_day <= days(m)) then
                    j = count(days <= query_day)
                    l = j
                    if (query_day /= days(j)) l = j+1
                    col(4) = results(j)%date
                    col(5) = results(l)%date
                    call price_essvi_grid(col,query_day,days,x,j,l,grid_essvi_call)
                end if
            end if

            ! The benchmark uses the original quotes and joint price-space
            ! repair. Its failure does not suppress a valid model price.
            if (joint_blocked) then
                col(15) = 'joint_fit_blocked'
            else if (joint%status /= qf_ok) then
                col(15) = calendar_fit_status_name(joint%status)
                col(19) = csv_real(joint%relaxation)
            else if (repaired_status /= qf_ok) then
                col(15) = curve_status_name(repaired_status)
            else
                col(19) = csv_real(joint%relaxation)
                benchmark = evaluate_repaired_surface(repaired,query_day,x)
                if (benchmark%status == vol_outside_grid) then
                    col(15) = 'outside_grid'
                else
                    col(15) = curve_status_name(benchmark%status)
                end if
                if (benchmark%status == qf_ok) then
                    col(16) = csv_real(benchmark%call_price)
                    col(17) = csv_real(benchmark%put_price)
                end if
            end if
            if (col(3) == 'ok' .and. col(15) == 'ok') then
                ! Use the unformatted prices for subtraction.
                col(18) = csv_real(grid_essvi_call-benchmark%call_price)
            end if
            call emit_columns(col)
        end do
        close(unit)
    end subroutine emit_essvi_grid

    subroutine price_essvi_grid(col,day,days,x,j,l,grid_essvi_call)
        character(*), intent(inout) :: col(:)
        integer, intent(in) :: day,days(:),j,l
        real(dp), intent(in) :: x
        real(dp), intent(out) :: grid_essvi_call
        real(dp) :: lo,hi,k,edge,weight,q0,q1,q,pv,f
        type(discount_point) :: d
        type(essvi_node) :: node
        type(ssvi_price) :: point

        lo = max(log(results(j)%repair%normalized_strike(1)),log(results(l)%repair%normalized_strike(1)))
        hi = min(log(results(j)%repair%normalized_strike(results(j)%n)), &
                 log(results(l)%repair%normalized_strike(results(l)%n)))
        if (lo > hi) return
        edge = 32*epsilon(x)*max(1._dp,abs(lo),abs(hi))
        if (x < lo-edge .or. x > hi+edge) return
        k = max(lo,min(hi,x))
        q0 = results(j)%value%dividend_factor
        q = q0
        if (j == l) then
            node = essvi_node(essvi%theta(j),essvi%rho(j),qf_ok)
        else
            weight = real(day-days(j),dp)/real(days(l)-days(j),dp)
            node = interpolate_essvi_node(essvi,j,weight)
            col(3) = ssvi_status_name(node%status)
            if (node%status /= qf_ok) return
            q1 = results(l)%value%dividend_factor
            q = exp((1-weight)*log(q0)+weight*log(q1))
        end if
        d = discount_at(rates,day)
        col(3) = curve_status_name(d%status)
        if (d%status /= qf_ok) return
        point = evaluate_ssvi(ssvi_parameters(node%rho,essvi%eta,essvi%gamma),node%theta,k)
        col(3) = ssvi_status_name(point%status)
        if (point%status /= qf_ok) return
        pv = spot*q
        f = pv/d%discount
        col(6) = csv_real(f*exp(k))
        col(7) = csv_real(f)
        col(8) = csv_real(d%discount)
        col(9) = csv_real(q)
        col(10) = csv_real(node%theta)
        col(11) = csv_real(node%rho)
        grid_essvi_call = pv*point%normalized_call
        col(12) = csv_real(grid_essvi_call)
        col(13) = csv_real(pv*point%normalized_put)
        col(14) = csv_real(sqrt(point%variance/d%years))
    end subroutine price_essvi_grid

    subroutine emit_essvi()
        integer :: j,k,train
        real(dp) :: x,pv,tol,bc,bp,ec,ep,bmiss,emiss,aim
        type(ssvi_price) :: base,point
        character(32) :: col(26)
        logical :: use_put
        if (holdout_mode) then
            if (.not. any([(any(results(j)%held_out),j=1,m)])) call die('--holdout needs an expiry with at least five strikes')
        end if
        call build_ssvi_fit()
        print '(a)','expiry,strike,log_moneyness,sample,status,repair_status,forward,repaired_call,'// &
            'ssvi_call,ssvi_put,essvi_call,essvi_put,ssvi_otm_error,essvi_otm_error,ssvi_spread_excess,essvi_spread_excess,'// &
            'ssvi_theta,essvi_theta,ssvi_rho,essvi_rho,essvi_eta,essvi_gamma,ssvi_training_rms,essvi_training_rms,'// &
            'optimizer_converged,used_shared_skew'
        do j = 1,m
            associate(row => results(j), repair => results(j)%repair)
                train = 0
                do k = 1,row%n
                    col = ''
                    col(1) = row%date
                    col(2) = csv_real(row%strikes(k))
                    col(4) = merge('held_out','training',row%held_out(k))
                    col(5) = ssvi_status_name(ssvi%status)
                    col(6) = call_fit_status_name(repair%status)
                    col(7) = csv_real(repair%parity%forward)
                    if (repair%status /= qf_ok) col(5) = 'repair_failed'
                    if (repair%status == qf_ok) then
                        x = log(row%strikes(k)/repair%parity%forward)
                        col(3) = csv_real(x)
                        use_put = x < 0
                        pv = repair%prepaid
                        tol = 64*epsilon(pv)*pv
                        associate(mark => row%marks(k))
                            if (row%held_out(k)) then
                                aim = merge(mark%put_bid+(mark%put_ask-mark%put_bid)/2, &
                                    mark%call_bid+(mark%call_ask-mark%call_bid)/2,use_put)
                            else
                                train = train+1
                                col(8) = csv_real(repair%call_price(train))
                                aim = merge(repair%put_price(train),repair%call_price(train),use_put)
                            end if
                            if (essvi%status == qf_ok) then
                                base = evaluate_ssvi(essvi%baseline%params,essvi%baseline%theta(j),x)
                                point = evaluate_essvi(essvi,j,x)
                                col(5) = ssvi_status_name(point%status)
                                if (base%status == qf_ok .and. point%status == qf_ok) then
                                    bc = pv*base%normalized_call
                                    bp = pv*base%normalized_put
                                    ec = pv*point%normalized_call
                                    ep = pv*point%normalized_put
                                    col(9) = csv_real(bc)
                                    col(10) = csv_real(bp)
                                    col(11) = csv_real(ec)
                                    col(12) = csv_real(ep)
                                    col(13) = csv_real(merge(bp,bc,use_put)-aim)
                                    col(14) = csv_real(merge(ep,ec,use_put)-aim)
                                    bmiss = max(0._dp,mark%call_bid-bc,bc-mark%call_ask,mark%put_bid-bp,bp-mark%put_ask)
                                    emiss = max(0._dp,mark%call_bid-ec,ec-mark%call_ask,mark%put_bid-ep,ep-mark%put_ask)
                                    col(15) = csv_real(merge(bmiss,0._dp,bmiss>tol))
                                    col(16) = csv_real(merge(emiss,0._dp,emiss>tol))
                                    col(17) = csv_real(essvi%baseline%theta(j))
                                    col(18) = csv_real(essvi%theta(j))
                                    col(19) = csv_real(essvi%baseline%params%rho)
                                    col(20) = csv_real(essvi%rho(j))
                                    col(21) = csv_real(essvi%eta)
                                    col(22) = csv_real(essvi%gamma)
                                    col(23) = csv_real(essvi%baseline%rms)
                                    col(24) = csv_real(essvi%rms)
                                    col(25) = merge('true ','false',essvi%converged)
                                    col(26) = merge('true ','false',essvi%used_shared_skew)
                                end if
                            end if
                        end associate
                    end if
                    call emit_columns(col)
                end do
            end associate
        end do
    end subroutine emit_essvi

    subroutine emit_ssvi()
        integer :: j,k
        real(dp) :: x,t,c,sc,miss,independent_miss,tol,pv
        type(ssvi_price) :: point
        type(svi_point) :: independent
        character(32) :: col(25)
        call build_ssvi_fit()
        print '(a)','expiry,strike,log_moneyness,status,repair_status,svi_status,forward,repaired_call,repaired_put,'// &
            'ssvi_call,ssvi_put,ssvi_iv,ssvi_call_error,ssvi_spread_excess,svi_call,svi_put,svi_call_error,'// &
            'svi_spread_excess,theta,rho,eta,gamma,panel_rms_price_error,optimizer_converged,additional_spread_excess'
        do j = 1,m
            associate(row => results(j), repair => results(j)%repair)
                t = actual_365_fixed(asof,iso_day(row%date))
                do k = 1,row%n
                    col = ''
                    col(1) = row%date
                    col(2) = csv_real(row%strikes(k))
                    col(5) = call_fit_status_name(repair%status)
                    col(7) = csv_real(repair%parity%forward)
                    if (repair%status /= qf_ok) then
                        col(4) = 'repair_failed'
                        col(6) = 'repair_failed'
                        call emit_columns(col)
                        cycle
                    end if
                    x = log(repair%normalized_strike(k))
                    pv = repair%prepaid
                    tol = 64*epsilon(pv)*pv
                    col(3) = csv_real(x)
                    col(4) = ssvi_status_name(ssvi%status)
                    col(6) = svi_status_name(row%svi%status)
                    col(8) = csv_real(repair%call_price(k))
                    col(9) = csv_real(repair%put_price(k))
                    independent = evaluate_svi(row%svi,x)
                    if (independent%status == qf_ok) then
                        sc = pv*independent%normalized_call
                        miss = max(0._dp,repair%lower(k)-sc,sc-repair%upper(k))
                        col(15) = csv_real(sc)
                        col(16) = csv_real(pv*independent%normalized_put)
                        col(17) = csv_real(sc-repair%call_price(k))
                        independent_miss = merge(miss,0._dp,miss>tol)
                        col(18) = csv_real(independent_miss)
                    end if
                    if (ssvi%status == qf_ok) then
                        point = evaluate_ssvi(ssvi%params,ssvi%theta(j),x)
                        col(4) = ssvi_status_name(point%status)
                        if (point%status == qf_ok) then
                            c = pv*point%normalized_call
                            miss = max(0._dp,repair%lower(k)-c,c-repair%upper(k))
                            col(10) = csv_real(c)
                            col(11) = csv_real(pv*point%normalized_put)
                            col(12) = csv_real(sqrt(point%variance/t))
                            col(13) = csv_real(c-repair%call_price(k))
                            miss = merge(miss,0._dp,miss>tol)
                            col(14) = csv_real(miss)
                            if (independent%status == qf_ok) col(25) = csv_real(max(0._dp,miss-independent_miss))
                            col(19) = csv_real(ssvi%theta(j))
                            col(20) = csv_real(ssvi%params%rho)
                            col(21) = csv_real(ssvi%params%eta)
                            col(22) = csv_real(ssvi%params%gamma)
                            col(23) = csv_real(ssvi%rms)
                            col(24) = merge('true ','false',ssvi%converged)
                        end if
                    end if
                    call emit_columns(col)
                end do
            end associate
        end do
    end subroutine emit_ssvi

    subroutine emit_svi()
        integer :: j,k
        real(dp) :: x,c,p,miss,t
        character(32) :: col(20)
        type(svi_point) :: point
        print '(a)','expiry,strike,log_moneyness,status,repair_status,forward,repaired_call,repaired_put,'// &
            'svi_call,svi_put,svi_iv,call_error,spread_excess,rms_price_error,theta,b,rho,m,sigma,optimizer_converged'
        do j = 1,m
            associate(row => results(j), repair => results(j)%repair, pfit => results(j)%svi%params)
                t = actual_365_fixed(asof,iso_day(row%date))
                do k = 1,row%n
                    col = ''
                    col(1) = row%date
                    col(2) = csv_real(row%strikes(k))
                    col(5) = call_fit_status_name(repair%status)
                    col(6) = csv_real(repair%parity%forward)
                    if (repair%status /= qf_ok) then
                        col(4) = 'repair_failed'
                    else
                        x = log(repair%normalized_strike(k))
                        col(3) = csv_real(x)
                        col(4) = svi_status_name(row%svi%status)
                        col(7) = csv_real(repair%call_price(k))
                        col(8) = csv_real(repair%put_price(k))
                        point = evaluate_svi(row%svi,x)
                        if (point%status == qf_ok) then
                            c = point%normalized_call*repair%prepaid
                            p = point%normalized_put*repair%prepaid
                            miss = max(0._dp,repair%lower(k)-c,c-repair%upper(k))
                            if (miss <= 64*epsilon(c)*repair%prepaid) miss = 0
                            col(9) = csv_real(c)
                            col(10) = csv_real(p)
                            col(11) = csv_real(sqrt(point%variance/t))
                            col(12) = csv_real(c-repair%call_price(k))
                            col(13) = csv_real(miss)
                            col(14) = csv_real(repair%prepaid*row%svi%rms)
                            col(15) = csv_real(pfit%theta)
                            col(16) = csv_real(pfit%b)
                            col(17) = csv_real(pfit%rho)
                            col(18) = csv_real(pfit%m)
                            col(19) = csv_real(pfit%sigma)
                            col(20) = merge('true ','false',row%svi%converged)
                        end if
                    end if
                    call emit_columns(col)
                end do
            end associate
        end do
    end subroutine emit_svi

    subroutine emit_svi_grid()
        integer :: unit,number,query_day,j,n,k
        character(10) :: date
        character(32) :: col(10)
        type(svi_point) :: point
        real(dp) :: x,u,w,t,c
        call open_grid(unit)
        print '(a)','date,log_moneyness,status,strike,forward,repaired_call,svi_call,svi_put,svi_iv,call_error'
        number = 1
        do while (next_grid(unit,number,date,query_day,x))
            col = ''
            col(1) = date
            col(2) = csv_real(x)
            col(3) = 'outside_grid'
            do j = 1,m
                if (results(j)%date /= date) cycle
                associate(row => results(j), repair => results(j)%repair)
                    if (repair%status /= qf_ok) then
                        col(3) = 'repair_failed'
                        exit
                    end if
                    point = evaluate_svi(row%svi,x)
                    col(3) = svi_status_name(point%status)
                    if (point%status /= qf_ok) exit
                    t = actual_365_fixed(asof,query_day)
                    n = row%n
                    u = max(repair%normalized_strike(1),min(exp(x),repair%normalized_strike(n)))
                    k = max(1,min(n-1,count(repair%normalized_strike <= u)))
                    w = (u-repair%normalized_strike(k))/(repair%normalized_strike(k+1)-repair%normalized_strike(k))
                    c = (1-w)*repair%call_price(k)+w*repair%call_price(k+1)
                    col(4) = csv_real(exp(x)*repair%parity%forward)
                    col(5) = csv_real(repair%parity%forward)
                    col(6) = csv_real(c)
                    col(7) = csv_real(repair%prepaid*point%normalized_call)
                    col(8) = csv_real(repair%prepaid*point%normalized_put)
                    col(9) = csv_real(sqrt(point%variance/t))
                    col(10) = csv_real(repair%prepaid*point%normalized_call-c)
                end associate
                exit
            end do
            call emit_columns(col)
        end do
        close(unit)
    end subroutine emit_svi_grid

    subroutine emit_svi_calendar()
        integer :: j,l
        character(32) :: col(8)
        type(svi_calendar_report) :: report
        print '(a)','earlier_expiry,later_expiry,status,overlap_log_moneyness_lower,overlap_log_moneyness_upper,'// &
            'sampled_log_moneyness,worst_sampled_variance_gap,samples'
        do j = 1,m-1
            do l = j+1,m
                report = check_svi_calendar(results(j)%svi,results(l)%svi)
                col(1) = results(j)%date
                col(2) = results(l)%date
                col(3) = svi_status_name(report%status)
                col(4) = csv_real(report%k_lower)
                col(5) = csv_real(report%k_upper)
                col(6) = csv_real(report%witness_k)
                col(7) = csv_real(report%worst_sampled_gap)
                col(8) = int_field(report%samples)
                call emit_columns(col)
            end do
        end do
    end subroutine emit_svi_calendar

    subroutine emit_svi_calendar_grid()
        integer :: unit,number,query_day,j,l
        integer, allocatable :: days(:)
        type(svi_calendar_report), allocatable :: adjacent(:)
        character(10) :: date
        character(32) :: col(14)
        real(dp) :: x
        days = iso_day(results(:m)%date)
        allocate(adjacent(m-1))
        do j = 1,m-1
            adjacent(j) = check_svi_calendar(results(j)%svi,results(j+1)%svi)
        end do
        call open_grid(unit)
        print '(a)','date,log_moneyness,status,earlier_expiry,later_expiry,strike,forward,discount,dividend_factor,'// &
            'normalized_call,call_price,put_price,iv_status,implied_vol'
        number = 1
        do while (next_grid(unit,number,date,query_day,x))
            col = ''
            col(1) = date
            col(2) = csv_real(x)
            col(3) = 'outside_grid'
            if (query_day >= days(1) .and. query_day <= days(m)) then
                j = count(days <= query_day)
                l = j
                if (query_day /= days(j)) l = j+1
                col(4) = results(j)%date
                col(5) = results(l)%date
                if (j == l) then
                    call price_svi_calendar(col,query_day,x,j,l,0._dp)
                else if (adjacent(j)%status == svi_calendar_unavailable .or. adjacent(j)%status == svi_calendar_disjoint) then
                    col(3) = svi_status_name(adjacent(j)%status)
                else if (x >= adjacent(j)%k_lower .and. x <= adjacent(j)%k_upper) then
                    if (adjacent(j)%status == qf_ok) then
                        call price_svi_calendar(col,query_day,x,j,l,real(query_day-days(j),dp)/real(days(l)-days(j),dp))
                    else
                        col(3) = svi_status_name(adjacent(j)%status)
                    end if
                end if
            end if
            call emit_columns(col)
        end do
        close(unit)
    end subroutine emit_svi_calendar_grid

    pure subroutine price_svi_calendar(col,day,x,j,l,weight,cash)
        character(*), intent(inout) :: col(:)
        integer, intent(in) :: day,j,l
        real(dp), intent(in) :: x,weight
        real(dp), intent(out), optional :: cash(2)
        type(svi_point) :: a,b
        type(discount_point) :: rate
        type(iv_result) :: iv
        real(dp) :: q0,q1,q,pv,f,u,c,p,quote
        integer :: side

        a = evaluate_svi(results(j)%svi,x)
        col(3) = svi_status_name(a%status)
        if (a%status /= qf_ok) return
        rate = discount_at(rates,day)
        col(3) = curve_status_name(rate%status)
        if (rate%status /= qf_ok) return
        q0 = results(j)%value%dividend_factor
        q = q0
        c = a%normalized_call
        p = a%normalized_put
        if (j /= l) then
            b = evaluate_svi(results(l)%svi,x)
            col(3) = svi_status_name(b%status)
            if (b%status /= qf_ok) return
            q1 = results(l)%value%dividend_factor
            q = exp((1-weight)*log(q0)+weight*log(q1))
            c = (1-weight)*a%normalized_call+weight*b%normalized_call
            p = (1-weight)*a%normalized_put+weight*b%normalized_put
        end if
        pv = spot*q
        f = pv/rate%discount
        u = exp(x)
        col(3) = 'ok'
        col(6) = csv_real(f*u)
        col(7) = csv_real(f)
        col(8) = csv_real(rate%discount)
        col(9) = csv_real(q)
        col(10) = csv_real(c)
        col(11) = csv_real(pv*c)
        col(12) = csv_real(pv*p)
        if (present(cash)) cash = [pv*c,pv*p]
        if (j == l) then
            col(13) = 'ok'
            col(14) = csv_real(sqrt(a%variance/rate%years))
        else
            side = merge(qf_call,qf_put,x >= 0)
            quote = merge(c,p,side == qf_call)
            iv = bsm_implied_vol(side,1._dp,u,rate%years,0._dp,0._dp,quote)
            call put_iv(iv,col(13),col(14))
        end if
    end subroutine price_svi_calendar

    subroutine emit_surface()
        type(smile_slice), allocatable :: slices(:)
        type(variance_surface) :: surface
        type(calendar_report) :: calendar
        character(32) :: col(21)
        integer :: j,k,status,used_total

        allocate(slices(m))
        status = qf_ok
        used_total = 0
        print '(a)', 'kind,date,strike,log_moneyness,side,status,forward,bid_status,bid_iv,mid_status,mid_iv,'// &
            'ask_status,ask_iv,total_variance,used,dropped,spread_violations,butterfly_violations,'// &
            'calendar_violations,calendar_tested_pairs,calendar_uncovered_pairs'
        do j = 1,m
            associate(fit => results(j)%smile_fit)
                if (fit%status == qf_ok) then
                    slices(j) = fit%smile
                    used_total = used_total+fit%used_count
                else
                    status = fit%status
                end if
                do k = 1,results(j)%n
                    associate(q => fit%quotes(k))
                        col = ''
                        col(1) = 'quote'
                        col(2) = results(j)%date
                        col(3) = csv_real(results(j)%strikes(k))
                        col(4) = csv_real(q%x)
                        col(6) = 'not_inverted'
                        if (q%side /= 0) then
                            col(5) = merge('C','P',q%side == qf_call)
                            col(6) = 'dropped'
                            if (q%used) then
                                col(6) = 'eligible_no_smile'
                                if (fit%status == qf_ok) col(6) = 'used'
                            end if
                        end if
                        col(7) = csv_real(fit%parity%forward)
                        call put_iv(q%bid,col(8),col(9))
                        call put_iv(q%mid,col(10),col(11))
                        call put_iv(q%ask,col(12),col(13))
                        if (q%used .and. fit%status == qf_ok) col(14) = csv_real((q%mid%vol*sqrt(fit%years))**2)
                        call emit_columns(col)
                    end associate
                end do
                col = ''
                col(1) = 'expiry'
                col(2) = results(j)%date
                col(6) = parity_status_name(fit%status)
                if (fit%parity%status == qf_ok) col(6) = vol_status_name(fit%status)
                col(7) = csv_real(fit%parity%forward)
                col(15) = '0'
                col(16) = int_field(results(j)%n)
                if (fit%status == qf_ok) then
                    col(15) = int_field(fit%used_count)
                    col(16) = int_field(results(j)%n-fit%used_count)
                end if
                if (fit%status == qf_ok .and. fit%used_count < results(j)%n) col(6) = 'partial_smile'
                if (fit%status == qf_ok) then
                    if (fit%butterfly%status == qf_ok) then
                        col(17) = int_field(fit%butterfly%spread_violations)
                        col(18) = int_field(fit%butterfly%butterfly_violations)
                    else
                        col(17:18) = 'not_checked'
                    end if
                end if
                call emit_columns(col)
            end associate
        end do
        col = ''
        col(1) = 'surface'
        col(6) = 'incomplete_surface'
        col(15) = int_field(used_total)
        if (status == qf_ok) call make_surface(slices,surface,status)
        if (status == qf_ok) then
            col(6) = 'ok'
            if (m == 1) col(6) = 'single_expiry'
            calendar = check_surface_calendar(surface)
            if (calendar%status == qf_ok) then
                col(19) = int_field(calendar%violations)
                col(20) = int_field(calendar%tested_pairs)
                col(21) = int_field(calendar%uncovered_pairs)
            else
                col(19:21) = 'not_checked'
            end if
        end if
        call emit_columns(col)
        if (allocated(grid_path)) call emit_grid(surface,status)
    end subroutine emit_surface

    subroutine open_grid(unit)
        integer, intent(out) :: unit
        integer :: rc
        character(4097) :: rec
        open(newunit=unit,file=grid_path,status='old',action='read',iostat=rc)
        if (rc /= 0) call die(grid_path//': cannot open grid CSV')
        call read_record(unit,rec,rc)
        if (rc /= 0) call die(grid_path//': cannot read grid header')
        if (rec(:3) == achar(239)//achar(187)//achar(191)) rec = rec(4:)
        if (rec /= 'date,log_moneyness') call die(grid_path//': expected header date,log_moneyness')
    end subroutine open_grid

    logical function next_grid(unit,number,date,query_day,x) result(found)
        integer, intent(in) :: unit
        integer, intent(inout) :: number
        character(10), intent(out) :: date
        integer, intent(out) :: query_day
        real(dp), intent(out) :: x
        integer :: rc
        character(256) :: grid_fields(2)
        character(4097) :: rec
        logical :: parsed
        found = .false.
        do
            call read_record(unit,rec,rc)
            if (rc == iostat_end) return
            number = number+1
            if (rc /= 0) call die(grid_path//':'//int_field(number)//': unreadable grid row')
            if (len_trim(rec) /= 0) exit
        end do
        call split_fields(trim(rec),grid_fields,parsed)
        if (.not. parsed) call die(grid_path//':'//int_field(number)//': invalid grid row')
        query_day = iso_day(grid_fields(1))
        call parse_real(grid_fields(2),x,parsed)
        if (.not. parsed .or. query_day == invalid_date) call die(grid_path//':'//int_field(number)//': invalid grid row')
        date = grid_fields(1)(:10)
        found = .true.
    end function next_grid

    subroutine emit_grid(surface,status)
        type(variance_surface), intent(in) :: surface
        integer, intent(in) :: status
        integer :: unit,query_day,number
        character(10) :: date
        character(32) :: col(21)
        type(vol_point) :: val
        real(dp) :: x
        call open_grid(unit)
        number = 1
        do while (next_grid(unit,number,date,query_day,x))
            col = ''
            col(1) = 'grid'
            col(2) = date
            col(4) = csv_real(x)
            if (status /= qf_ok) then
                col(6) = 'incomplete_surface'
            else if (query_day < iso_day(results(1)%date)) then
                ! Do not silently use a flat short volatility in this workflow.
                col(6) = 'outside_grid'
            else
                val = evaluate_surface(surface,actual_365_fixed(asof,query_day),x)
                col(6) = vol_status_name(val%status)
                col(11) = csv_real(val%volatility)
                col(14) = csv_real(val%variance)
            end if
            call emit_columns(col)
        end do
        close(unit)
    end subroutine emit_grid

    subroutine emit_repaired_grid()
        integer :: unit,number,query_day,base,ncols,bounds_end,j
        integer, allocatable :: days(:)
        type(svi_calendar_report), allocatable :: adjacent(:)
        character(10) :: date
        character(36) :: col(45)
        character(:), allocatable :: heading
        type(repaired_point) :: point
        real(dp) :: x
        call open_grid(unit)
        heading = 'date,log_moneyness,status,strike,forward,discount,dividend_factor,'// &
            'normalized_call,call_price,put_price,iv_status,implied_vol,min_spread_relaxation'
        base = 13
        if (quadratic_mode) then
            heading = heading//',interpolation'
            base = base+1
        end if
        ncols = base
        if (bounds_mode) then
            heading = heading//',bounds_status,call_lower_bound,call_upper_bound,put_lower_bound,put_upper_bound'
            ncols = ncols+5
        end if
        if (calendar_bounds_mode) then
            heading = heading//',calendar_bounds_status,calendar_call_lower_bound,calendar_call_upper_bound,'// &
                'calendar_put_lower_bound,calendar_put_upper_bound'
            ncols = ncols+5
        end if
        bounds_end = ncols
        if (coverage_mode) then
            heading = heading//coverage_heading('earlier')//coverage_heading('later')// &
                ',coverage_svi_status,coverage_svi_call,coverage_svi_put,svi_minus_repaired_call,svi_minus_repaired_put'
            ncols = ncols+21
            days = iso_day(results(:m)%date)
            allocate(adjacent(m-1))
            do j = 1,m-1
                adjacent(j) = check_svi_calendar(results(j)%svi,results(j+1)%svi)
            end do
        end if
        print '(a)',heading
        number = 1
        do while (next_grid(unit,number,date,query_day,x))
            col = ''
            col(1) = date
            col(2) = csv_real(x)
            point%status = vol_outside_grid
            if (joint_blocked) then
                col(3) = 'joint_fit_blocked'
            else if (joint%status /= qf_ok) then
                col(3) = calendar_fit_status_name(joint%status)
                col(13) = csv_real(joint%relaxation)
            else if (repaired_status /= qf_ok) then
                col(3) = curve_status_name(repaired_status)
            else
                col(13) = csv_real(joint%relaxation)
                if (quadratic_mode) col(14) = repaired_interpolation_name(repaired)
                point = evaluate_repaired_surface(repaired,query_day,x)
                if (point%status == vol_outside_grid) then
                    col(3) = 'outside_grid'
                else
                    col(3) = curve_status_name(point%status)
                end if
                if (point%status == qf_ok) then
                    col(4) = csv_real(point%strike)
                    col(5) = csv_real(point%forward)
                    col(6) = csv_real(point%discount)
                    col(7) = csv_real(point%dividend_factor)
                    col(8) = csv_real(point%normalized_call)
                    col(9) = csv_real(point%call_price)
                    col(10) = csv_real(point%put_price)
                    call put_iv(point%iv,col(11),col(12))
                end if
            end if
            if (bounds_mode) call fill_bounds_columns(col(base+1:base+5),col(3),query_day,x,.false.)
            if (calendar_bounds_mode) call fill_bounds_columns(col(bounds_end-4:bounds_end),col(3),query_day,x,.true.)
            if (coverage_mode) call fill_coverage_columns(col(bounds_end+1:ncols),query_day,x,days,adjacent,point,col(3))
            call emit_columns(col(:ncols))
        end do
        close(unit)
    end subroutine emit_repaired_grid

    pure function coverage_heading(prefix) result(name)
        character(*), intent(in) :: prefix
        character(:), allocatable :: name
        name = ','//prefix//'_expiry,'//prefix//'_bracket_status,'//prefix//'_lower_strike,'//prefix//'_upper_strike,'// &
            prefix//'_distance_down,'//prefix//'_distance_up,'//prefix//'_gap,'//prefix//'_gap_over_forward'
    end function coverage_heading

    pure subroutine fill_coverage_columns(col,day,x,days,adjacent,point,price_status)
        character(*), intent(out) :: col(21)
        integer, intent(in) :: day,days(:)
        real(dp), intent(in) :: x
        type(svi_calendar_report), intent(in) :: adjacent(:)
        type(repaired_point), intent(in) :: point
        character(*), intent(in) :: price_status
        character(36) :: svi_col(14)
        real(dp) :: weight,cash(2)
        integer :: j,l

        col = ''
        col(17) = 'outside_grid'
        if (day < days(1) .or. day > days(size(days))) then
            col(2) = 'outside_grid'
            return
        end if
        j = count(days <= day)
        l = j
        if (day /= days(j)) l = j+1
        call fill_bracket(col(:8),results(j),x)
        if (l /= j) call fill_bracket(col(9:16),results(l),x)

        if (l == j) then
            if (col(2) /= 'ok') then
                col(17) = col(2)
                return
            end if
            if (results(j)%svi_repair_failed) then
                col(17) = 'repair_failed'
                return
            end if
            weight = 0
        else
            if (adjacent(j)%status == svi_calendar_unavailable .or. adjacent(j)%status == svi_calendar_disjoint) then
                col(17) = svi_status_name(adjacent(j)%status)
                return
            end if
            if (x < adjacent(j)%k_lower .or. x > adjacent(j)%k_upper) return
            if (adjacent(j)%status /= qf_ok) then
                col(17) = svi_status_name(adjacent(j)%status)
                return
            end if
            weight = real(day-days(j),dp)/real(days(l)-days(j),dp)
        end if
        svi_col = ''
        call price_svi_calendar(svi_col,day,x,j,l,weight,cash)
        col(17) = svi_col(3)
        if (col(17) /= 'ok') return
        col(18:19) = svi_col(11:12)
        if (price_status == 'ok') then
            col(20) = csv_real(cash(1)-point%call_price)
            col(21) = csv_real(cash(2)-point%put_price)
        end if
    end subroutine fill_coverage_columns

    pure subroutine fill_bracket(col,row,x)
        character(*), intent(out) :: col(8)
        type(fit_row), intent(in) :: row
        real(dp), intent(in) :: x
        type(strike_bracket) :: bracket
        col = ''
        col(1) = row%date
        col(2) = parity_status_name(row%value%status)
        if (row%value%status /= qf_ok) return
        bracket = find_strike_bracket(row%strikes,row%value%forward,x)
        col(2) = vol_status_name(bracket%status)
        if (bracket%status /= qf_ok) return
        col(3) = csv_real(bracket%lower)
        col(4) = csv_real(bracket%upper)
        col(5) = csv_real(bracket%distance_down)
        col(6) = csv_real(bracket%distance_up)
        col(7) = csv_real(bracket%width)
        col(8) = csv_real(bracket%width_over_forward)
    end subroutine fill_bracket

    pure subroutine fill_bounds_columns(col,status,day,x,calendar)
        character(*), intent(out) :: col(5)
        character(*), intent(in) :: status
        integer, intent(in) :: day
        real(dp), intent(in) :: x
        logical, intent(in) :: calendar
        type(repaired_bounds) :: bound
        col = ''
        col(1) = status
        if (status /= 'ok') return
        if (calendar) then
            bound = evaluate_calendar_repaired_bounds(repaired,day,x)
        else
            bound = evaluate_repaired_bounds(repaired,day,x)
        end if
        col(1) = repaired_bounds_status_name(bound%status)
        if (bound%status /= qf_ok) return
        col(2) = csv_real(bound%call_lower)
        col(3) = csv_real(bound%call_upper)
        col(4) = csv_real(bound%put_lower)
        col(5) = csv_real(bound%put_upper)
    end subroutine fill_bounds_columns

    pure subroutine put_iv(iv,state,text)
        type(iv_result), intent(in) :: iv
        character(*), intent(out) :: state,text
        state = status_name(iv%status)
        if (iv%status == quote_not_inverted) state = 'not_inverted'
        text = ''
        if (iv%status == qf_ok .or. iv%status == qf_at_lower) text = csv_real(iv%vol)
    end subroutine put_iv

    pure function int_field(n) result(field)
        integer, intent(in) :: n
        character(:), allocatable :: field
        character(32) :: buffer
        write(buffer,'(i0)') n
        field = trim(buffer)
    end function int_field

    subroutine emit_columns(col)
        character(*), intent(in) :: col(:)
        integer :: j
        character(:), allocatable :: line
        line = trim(col(1))
        do j = 2,size(col)
            line = line//','//trim(col(j))
        end do
        print '(a)',line
    end subroutine emit_columns

    subroutine row_error(detail)
        character(*), intent(in) :: detail
        character(32) :: number
        write(number,'(i0)') row
        call die(path//':'//trim(number)//': '//detail)
    end subroutine row_error

    subroutine usage()
        call die('Usage: european_parity_chain PAIRED.csv RATES.csv --valuation-date=YYYY-MM-DD --spot=VALUE '// &
            '[--extrapolate] [--factors | --repair [--adjust-forward] | --forward-range | '// &
            '--forward-widening | --calendar-repair '// &
            '[--grid=FILE [--quadratic] [--bounds] [--calendar-bounds] [--strike-coverage]] | '// &
            '--surface [--grid=FILE] | '// &
            '--svi [--grid=FILE] | --svi-calendar [--grid=FILE] | --ssvi | --essvi [--holdout | --grid=FILE]]')
    end subroutine usage

    subroutine die(detail)
        character(*), intent(in) :: detail
        write(error_unit,'(a)') detail
        stop 2
    end subroutine die

    function argument(j) result(value)
        integer, intent(in) :: j
        character(:), allocatable :: value
        integer :: length,status
        call get_command_argument(j,length=length,status=status)
        if (status /= 0 .or. length == 0) call usage()
        allocate(character(length)::value)
        call get_command_argument(j,value,status=status)
        if (status /= 0) call usage()
    end function argument
end program european_parity_chain
