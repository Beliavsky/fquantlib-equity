! Reproducible triangulation of 3D native FD, independent MC and the
! QuantLib 1.41 two-factor Heston limit already present in benchmarks/.
program verify_heston_hw_cash
    use qf_equity, only: dp,qf_call,qf_put,qf_ok
    use qf_heston, only: heston_parameters,heston_hw_rate_parameters
    use qf_hybrid_hw_path, only: hybrid_hw_model
    use qf_hybrid_hw_bermudan, only: hybrid_hw_bermudan_strip,hybrid_hw_bermudan_result
    use qf_heston_hw_fd
    use qf_cash
    use qf_exercise
    implicit none
    integer, parameter :: sides(2)=[qf_call,qf_put]
    real(dp), parameter :: strikes(2)=[90._dp,105._dp],ql(2)=[12.695315366303646_dp,18.253160547601950_dp]
    type(hybrid_hw_model) :: m
    type(hybrid_hw_bermudan_result) :: mc(2)
    type(heston_hw_fd_result) :: fd
    type(cash_dividends) :: jumps
    type(exercise_schedule) :: exercise
    integer :: a,j,st,nr
    real(dp) :: ref,se,diff
    logical :: before
    m=hybrid_hw_model(heston_parameters(.04_dp,1.3_dp,.045_dp,.34_dp,-.45_dp), &
        heston_hw_rate_parameters(.15_dp,0._dp),.06_dp,.05_dp,0._dp,2._dp)
    call make_exercise_schedule([183._dp/365,1._dp],exercise,st)
    if (st/=qf_ok) error stop 'schedule'
    call make_cash_dividends([183._dp/365,480._dp/365],[8._dp,5._dp],jumps,st)
    if (st/=qf_ok) error stop 'cash'
    print '(a)', 'case,side,strike,fd,reference,mc_se'
    do a=1,3
        before=a<=2
        nr=7
        if (a>1) then
            m%rates%rate_vol=.035_dp
            m%stock_rate_correlation=.5_dp
            nr=25
            mc=hybrid_hw_bermudan_strip(sides,100._dp,strikes,m,exercise,32000,100000,80,615,jumps, &
                                       exercise_before_cash=before)
            if (any(mc%status/=qf_ok)) error stop 'MC'
        end if
        do j=1,2
            fd=heston_hw_fd_price(sides(j),100._dp,strikes(j),m%forward_time,m%risk_free,m%dividend_yield, &
                m%equity,m%rates,m%stock_rate_correlation,177,43,nr,144,exercise=exercise,dividends=jumps, &
                exercise_before_cash=before)
            if (fd%status/=qf_ok) error stop 'FD'
            ref=ql(j)
            se=0
            if (a>1) then
                ref=mc(j)%price
                se=mc(j)%standard_error
            end if
            diff=abs(fd%price-ref)
            print '(i0,a,i0,4(a,f15.8))',a,',',sides(j),',',strikes(j),',',fd%price,',',ref,',',se
            if (a==1.and.diff>.04_dp) error stop 'two-factor QuantLib limit'
            if (a>1.and.diff>4*se+.025_dp) error stop 'MC comparison'
        end do
    end do
end program
