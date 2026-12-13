module qf_curve_csv
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok
    use qf_dates, only: iso_day,invalid_date
    use qf_discount, only: discount_curve,make_discount_curve
    use qf_chain_text, only: split_fields,read_record,parse_real
    implicit none
    private
    public :: load_discount_curve_csv
contains
    subroutine load_discount_curve_csv(path,asof,extrapolate,curve,message)
        character(*), intent(in) :: path
        integer, intent(in) :: asof
        logical, intent(in) :: extrapolate
        type(discount_curve), intent(out) :: curve
        character(:), allocatable, intent(out) :: message
        integer, allocatable :: days(:),new_days(:)
        real(dp), allocatable :: discounts(:),new_discounts(:)
        integer :: u,n,day,status,row
        real(dp) :: disc
        logical :: ok
        character(4097) :: record
        character(256) :: fields(2)
        character(32) :: label
        character(512) :: msg
        message = ''
        open(newunit=u,file=path,action='read',status='old',iostat=status,iomsg=msg)
        if (status /= 0) then
            message = path//': '//trim(msg)
            return
        end if
        call read_record(u,record,status)
        if (status /= 0) then
            message = path//': cannot read CSV header'
            close(u)
            return
        end if
        if (record(:3) == achar(239)//achar(187)//achar(191)) record = record(4:)
        if (record /= 'date,discount') then
            message = path//': expected header date,discount'
            close(u)
            return
        end if
        allocate(days(16),discounts(16))
        row = 1
        n = 0
        do
            call read_record(u,record,status)
            if (status == iostat_end) exit
            row = row+1
            write(label,'(i0)') row
            if (status /= 0) then
                message = path//':'//trim(label)//': unreadable curve row'
                exit
            end if
            if (len_trim(record) == 0) cycle
            call split_fields(trim(record),fields,ok)
            if (.not. ok) then
                message = path//':'//trim(label)//': bad curve CSV'
                exit
            end if
            day = iso_day(fields(1))
            if (day == invalid_date) then
                message = path//':'//trim(label)//': invalid pillar date'
                exit
            end if
            if (day < asof) then
                message = path//':'//trim(label)//': pillar before valuation'
                exit
            end if
            call parse_real(fields(2),disc,ok)
            if (.not. ok .or. disc < 1.e-100_dp .or. disc > 1.e100_dp) then
                message = path//':'//trim(label)//': invalid discount factor'
                exit
            end if
            if (day == asof .and. disc /= 1) then
                message = path//':'//trim(label)//': valuation discount must equal 1'
                exit
            end if
            if (n > 0) then
                if (day <= days(n)) then
                    message = path//':'//trim(label)//': pillar dates must strictly increase'
                    exit
                end if
            end if
            if (n == size(days)) then
                allocate(new_days(2*n),new_discounts(2*n))
                new_days(:n) = days
                new_discounts(:n) = discounts
                call move_alloc(new_days,days)
                call move_alloc(new_discounts,discounts)
            end if
            n = n+1
            days(n) = day
            discounts(n) = disc
        end do
        close(u)
        if (len(message) /= 0) return
        call make_discount_curve(asof,days(:n),discounts(:n),curve,status,extrapolate)
        if (status /= qf_ok) message = path//': curve requires at least one future pillar'
    end subroutine load_discount_curve_csv

end module qf_curve_csv
