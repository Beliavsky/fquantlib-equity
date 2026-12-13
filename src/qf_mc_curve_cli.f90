! Common dated-curve flags for the four Monte Carlo front ends.
module qf_mc_curve_cli
    use qf_equity, only: dp,qf_ok
    use qf_dates, only: iso_day,invalid_date,actual_365_fixed
    use qf_discount, only: discount_curve,forward_path,discount_forward_path,curve_status_name
    use qf_curve_csv, only: load_discount_curve_csv
    implicit none
    private
    character(*), parameter :: asof_prefix='--valuation-date=',rate_prefix='--curve=',yield_prefix='--dividend-curve='
    type, public :: mc_curve_args
        private
        integer :: asof=invalid_date
        character(:), allocatable :: rate_file,yield_file
        logical :: rate_extrap=.false.,yield_extrap=.false.
    end type mc_curve_args
    public :: read_mc_curve_flag,load_mc_curves,forward_path,parse_mc_maturity
contains
    subroutine read_mc_curve_flag(arg,options,handled)
        character(*), intent(in) :: arg
        type(mc_curve_args), intent(inout) :: options
        logical, intent(out) :: handled
        handled=.true.
        if (index(arg,asof_prefix)==1) then
            if (options%asof/=invalid_date) error stop 'Duplicate --valuation-date'
            options%asof=iso_day(trim(arg(len(asof_prefix)+1:)))
            if (options%asof==invalid_date) error stop 'Expected --valuation-date=YYYY-MM-DD'
        else if (index(arg,rate_prefix)==1) then
            if (allocated(options%rate_file)) error stop 'Duplicate --curve'
            options%rate_file=trim(arg(len(rate_prefix)+1:))
            if (len(options%rate_file)==0) error stop 'Missing --curve filename'
        else if (index(arg,yield_prefix)==1) then
            if (allocated(options%yield_file)) error stop 'Duplicate --dividend-curve'
            options%yield_file=trim(arg(len(yield_prefix)+1:))
            if (len(options%yield_file)==0) error stop 'Missing --dividend-curve filename'
        else if (arg=='--extrapolate') then
            options%rate_extrap=.true.
        else if (arg=='--dividend-extrapolate') then
            options%yield_extrap=.true.
        else
            handled=.false.
        end if
    end subroutine read_mc_curve_flag

    subroutine parse_mc_maturity(field,options,t,expiry)
        character(*), intent(in) :: field
        type(mc_curve_args), intent(in) :: options
        real(dp), intent(out) :: t
        integer, intent(out), optional :: expiry
        integer :: day,ios
        day=invalid_date
        if (options%asof==invalid_date) then
            if (len_trim(field)==0 .or. verify(trim(field),'0123456789+-.eEdD')/=0) error stop 'Invalid maturity in years'
            read(field,*,iostat=ios) t
            if (ios/=0) error stop 'Invalid maturity in years'
        else
            day=iso_day(trim(field))
            if (day==invalid_date .or. day<options%asof) error stop 'Invalid ISO expiry date'
            t=actual_365_fixed(options%asof,day)
        end if
        if (present(expiry)) expiry=day
    end subroutine parse_mc_maturity

    subroutine load_mc_curves(field,options,t,rate_path,yield_path)
        character(*), intent(in) :: field
        type(mc_curve_args), intent(in) :: options
        real(dp), intent(out) :: t
        type(forward_path), allocatable, intent(out) :: rate_path,yield_path
        integer :: expiry
        if (options%rate_extrap .and. .not. allocated(options%rate_file)) error stop '--extrapolate requires --curve'
        if (options%yield_extrap .and. .not. allocated(options%yield_file)) &
            error stop '--dividend-extrapolate requires --dividend-curve'
        if (options%asof==invalid_date) then
            if (allocated(options%rate_file) .or. allocated(options%yield_file)) &
                error stop 'A curve requires --valuation-date=YYYY-MM-DD'
        end if
        call parse_mc_maturity(field,options,t,expiry)
        if (allocated(options%rate_file)) call load_one(options%rate_file,options%rate_extrap,rate_path)
        if (allocated(options%yield_file)) call load_one(options%yield_file,options%yield_extrap,yield_path)
    contains
        subroutine load_one(file,extrapolate,path)
            character(*), intent(in) :: file
            logical, intent(in) :: extrapolate
            type(forward_path), allocatable, intent(out) :: path
            type(discount_curve) :: curve
            character(:), allocatable :: message
            integer :: status
            call load_discount_curve_csv(file,options%asof,extrapolate,curve,message)
            if (len(message)>0) error stop message
            allocate(path)
            call discount_forward_path(curve,expiry,path,status)
            if (status/=qf_ok) error stop file//': '//curve_status_name(status)
        end subroutine load_one
    end subroutine load_mc_curves
end module qf_mc_curve_cli
