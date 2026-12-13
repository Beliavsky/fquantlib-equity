program european_curve_chain
    use iso_fortran_env, only: error_unit,iostat_end
    use ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,qf_expired,iv_result
    use qf_dates, only: iso_day,invalid_date
    use qf_discount, only: discount_curve,discount_point,discount_at,curve_status_name
    use qf_curve_csv, only: load_discount_curve_csv
    use qf_european_curve, only: curve_option_result,european_curve_price,european_curve_iv
    use qf_chain_text, only: split_fields,read_record,parse_real,valid_id,csv_real,record_too_long
    implicit none
    character(*), parameter :: prefix = '--valuation-date='
    character(*), parameter :: dividend_prefix = '--dividend-curve='
    character(*), parameter :: base_header = 'id,side,spot,strike,expiry,'
    character(*), parameter :: result_header = &
        'line,id,status,years,discount,model_price,volatility,delta,gamma,vega,parallel_rho,price_error,vol_uncertainty'
    type(discount_curve) :: curve,dividend_curve
    integer :: asof,j,unit,ios,line_number
    logical :: extrapolate,dividend_extrapolate,price_mode
    character(:), allocatable :: flag,chain_path,curve_path,curve_error,dividend_path,chain_header
    character(4097) :: line
    real(dp) :: nan

    asof = invalid_date
    extrapolate = .false.
    dividend_extrapolate = .false.
    price_mode = .false.
    if (command_argument_count() < 3 .or. command_argument_count() > 7) call usage()
    do j = 3,command_argument_count()
        flag = argument(j)
        select case(flag)
        case('--extrapolate')
            if (extrapolate) call die('duplicate --extrapolate flag')
            extrapolate = .true.
        case('--dividend-extrapolate')
            if (dividend_extrapolate) call die('duplicate --dividend-extrapolate flag')
            dividend_extrapolate = .true.
        case('--price')
            if (price_mode) call die('duplicate --price flag')
            price_mode = .true.
        case default
            if (index(flag,dividend_prefix) == 1) then
                if (allocated(dividend_path)) call die('duplicate --dividend-curve flag')
                dividend_path = flag(len(dividend_prefix)+1:)
                if (len(dividend_path) == 0) call die('--dividend-curve requires a CSV path')
                cycle
            end if
            if (index(flag,prefix) /= 1) call usage()
            if (asof /= invalid_date) call die('duplicate --valuation-date flag')
            asof = iso_day(flag(len(prefix)+1:))
            if (asof == invalid_date) call die('--valuation-date requires a valid YYYY-MM-DD date')
        end select
    end do
    if (asof == invalid_date) call usage()
    chain_path = argument(1)
    curve_path = argument(2)
    call load_discount_curve_csv(curve_path,asof,extrapolate,curve,curve_error)
    if (len(curve_error) /= 0) call die(curve_error)
    chain_header = base_header
    if (allocated(dividend_path)) then
        call load_discount_curve_csv(dividend_path,asof,dividend_extrapolate,dividend_curve,curve_error)
        if (len(curve_error) /= 0) call die(curve_error)
    else
        if (dividend_extrapolate) call die('--dividend-extrapolate requires --dividend-curve')
        chain_header = chain_header//'dividend_yield,'
    end if
    call open_input(chain_path,unit)
    if (price_mode) then
        call expect(unit,chain_header//'volatility',chain_path)
    else
        call expect(unit,chain_header//'price',chain_path)
    end if
    print '(a)', result_header
    nan = ieee_value(0._dp,ieee_quiet_nan)
    line_number = 1
    do
        call read_record(unit,line,ios)
        if (ios == iostat_end) exit
        line_number = line_number+1
        if (ios == record_too_long) then
            call reject(line_number,'','bad_csv')
            cycle
        end if
        if (ios /= 0) call die(chain_path//': error reading CSV record')
        if (len_trim(line) > 0) call price_row(trim(line),line_number)
    end do
    close(unit)
contains
    subroutine usage()
        call die('Usage: european_curve_chain CHAIN.csv CURVE.csv --valuation-date=YYYY-MM-DD '// &
            '[--price] [--extrapolate] [--dividend-curve=FILE [--dividend-extrapolate]]')
    end subroutine usage

    subroutine die(message)
        character(*), intent(in) :: message
        write(error_unit,'(a)') message
        stop 2
    end subroutine die

    function argument(i) result(value)
        integer, intent(in) :: i
        character(:), allocatable :: value
        integer :: n,status
        call get_command_argument(i,length=n,status=status)
        if (status /= 0 .or. n == 0) call usage()
        allocate(character(n)::value)
        call get_command_argument(i,value,status=status)
        if (status /= 0) call usage()
    end function argument

    subroutine open_input(path,u)
        character(*), intent(in) :: path
        integer, intent(out) :: u
        integer :: status
        character(512) :: msg
        open(newunit=u,file=path,action='read',status='old',iostat=status,iomsg=msg)
        if (status /= 0) call die(path//': '//trim(msg))
    end subroutine open_input

    subroutine expect(u,heading,path)
        integer, intent(in) :: u
        character(*), intent(in) :: heading,path
        character(4097) :: record
        integer :: status
        call read_record(u,record,status)
        if (status /= 0) call die(path//': cannot read CSV header')
        if (record(:3) == achar(239)//achar(187)//achar(191)) record = record(4:)
        if (record /= heading) call die(path//': expected header '//heading)
    end subroutine expect

    subroutine reject(row,id,status)
        integer, intent(in) :: row
        character(*), intent(in) :: id,status
        print '(i0,5a)',row,',',trim(id),',',status,repeat(',',10)
    end subroutine reject

    subroutine price_row(record,row)
        character(*), intent(in) :: record
        integer, intent(in) :: row
        character(256) :: fields(7)
        integer :: count
        real(dp) :: spot,strike,input,q,vol
        type(discount_point) :: point
        type(iv_result) :: iv
        type(curve_option_result) :: model
        integer :: side,expiry,status
        logical :: ok
        count = size(fields)
        if (allocated(dividend_path)) count = count-1
        call split_fields(record,fields(:count),ok)
        if (.not. ok) then
            call reject(row,'','bad_csv')
            return
        end if
        if (.not. valid_id(fields(1))) then
            call reject(row,'','bad_csv')
            return
        end if
        select case(fields(2))
        case('C','c')
            side = qf_call
        case('P','p')
            side = qf_put
        case default
            call reject(row,fields(1),'bad_side')
            return
        end select
        expiry = iso_day(fields(5))
        if (expiry == invalid_date) then
            call reject(row,fields(1),'bad_expiry_date')
            return
        end if
        call parse_real(fields(3),spot,ok)
        if (ok) call parse_real(fields(4),strike,ok)
        if (ok) call parse_real(fields(count),input,ok)
        q = 0
        if (ok .and. .not. allocated(dividend_path)) call parse_real(fields(6),q,ok)
        if (.not. ok) then
            call reject(row,fields(1),'bad_number')
            return
        end if
        point = discount_at(curve,expiry)
        if (point%status /= qf_ok) then
            call reject(row,fields(1),curve_status_name(point%status))
            return
        end if
        if (allocated(dividend_path)) then
            block
                type(discount_point) :: dividend
                dividend = discount_at(dividend_curve,expiry)
                if (dividend%status /= qf_ok) then
                    call reject(row,fields(1),'dividend_'//curve_status_name(dividend%status))
                    return
                end if
            end block
        end if
        iv = iv_result(nan,nan,nan,qf_ok)
        if (price_mode) then
            model = model_price(side,spot,strike,expiry,q,input)
            status = model%status
            vol = nan
            if (status == qf_ok) vol = input
        else
            if (allocated(dividend_path)) then
                iv = european_curve_iv(side,spot,strike,expiry,dividend_curve,input,curve)
            else
                iv = european_curve_iv(side,spot,strike,expiry,q,input,curve)
            end if
            status = iv%status
            vol = iv%vol
            model = curve_option_result(nan,nan,nan,nan,nan,status)
            if (ieee_is_finite(vol)) model = model_price(side,spot,strike,expiry,q,vol)
            if (status == qf_expired) model = model_price(side,spot,strike,expiry,q,0._dp)
        end if
        print '(i0,24a)',row,',',trim(fields(1)),',',curve_status_name(status), &
            ',',csv_real(point%years),',',csv_real(point%discount),',',csv_real(model%price), &
            ',',csv_real(vol),',',csv_real(model%delta),',',csv_real(model%gamma),',',csv_real(model%vega), &
            ',',csv_real(model%parallel_rho),',',csv_real(iv%price_error),',',csv_real(iv%vol_uncertainty)
    end subroutine price_row

    pure elemental function model_price(side,spot,strike,expiry,q,vol) result(model)
        integer, intent(in) :: side,expiry
        real(dp), intent(in) :: spot,strike,q,vol
        type(curve_option_result) :: model
        ! With a curve, never also apply a scalar yield.
        if (allocated(dividend_path)) then
            model = european_curve_price(side,spot,strike,expiry,dividend_curve,vol,curve)
        else
            model = european_curve_price(side,spot,strike,expiry,q,vol,curve)
        end if
    end function model_price
end program european_curve_chain
