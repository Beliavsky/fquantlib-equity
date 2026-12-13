program test_surface
    use iso_fortran_env, only: error_unit, iostat_end
    use qf_equity
    use qf_surface
    implicit none
    type(smile_slice) :: slices(3), other
    type(variance_surface) :: surface
    type(vol_point) :: point, arr(3)
    type(butterfly_report) :: bf
    type(calendar_report) :: cal
    type(bsm_result) :: bs(3)
    type(iv_result) :: ivs(3)
    real(dp), parameter :: kgrid(4) = [75._dp,95._dp,105._dp,140._dp]
    real(dp), parameter :: years(3) = [.2_dp,.6_dp,1.4_dp]
    real(dp), parameter :: vols(4,3) = reshape([.32_dp,.225_dp,.20_dp,.24_dp, &
        .29_dp,.23_dp,.22_dp,.25_dp,.27_dp,.24_dp,.235_dp,.26_dp],[4,3])
    real(dp) :: t,k,w,v, quotes(3)
    integer :: status,j,ios,u,rows,row_status(3)
    character(120) :: line

    do j = 1,3
        call make_smile(years(j),kgrid,vols(:,j),axis_strike,slices(j),status)
        call require(status == qf_ok,'build strike smiles')
    end do
    call make_surface(slices,surface,status)
    call require(status == qf_ok,'build strike surface')
    open(newunit=u,file='fixtures/surface_quantlib_1_41.csv',status='old',action='read')
    read(u,'(a)') line
    rows = 0
    do
        read(u,*,iostat=ios) t,k,w,v
        if (ios == iostat_end) exit
        call require(ios == 0,'surface fixture read')
        point = evaluate_surface_for_strike(surface,t,k,flat_wings=.true.,flat_long_vol=.true.)
        call require(point%status == qf_ok,'QuantLib fixture status')
        call close_to(point%variance,w,'QuantLib total variance')
        call close_to(point%volatility,v,'QuantLib volatility')
        rows = rows+1
    end do
    close(u)
    call require(rows == 72,'surface fixture coverage')
    point = evaluate_surface(surface,1.5_dp,100._dp)
    call require(point%status == vol_outside_grid,'long expiry rejected by default')
    point = evaluate_surface(surface,.5_dp,150._dp)
    call require(point%status == vol_outside_grid,'wing rejected by default')
    cal = check_surface_calendar(surface)
    call require(cal%status == vol_not_applicable,'no fixed-strike calendar assumption')

    ! First expiry has a sharply high middle node; second expiry has a ragged grid.
    call make_smile(1._dp,[-.2_dp,0._dp,.2_dp],[.2_dp,.6_dp,.2_dp],axis_log_moneyness,slices(1),status)
    call require(status == qf_ok,'first ragged smile')
    call make_smile(2._dp,[-.1_dp,.1_dp,.3_dp],[.3_dp,.3_dp,.3_dp],axis_log_moneyness,slices(2),status)
    call require(status == qf_ok,'second ragged smile')
    call make_smile(3._dp,[.4_dp,.6_dp],[.4_dp,.4_dp],axis_log_moneyness,slices(3),status)
    call require(status == qf_ok,'disconnected smile')
    call make_surface(slices,surface,status)
    call require(status == qf_ok,'build ragged grid')
    arr = evaluate_surface(surface,[1._dp,1.5_dp,2._dp],[-.15_dp,0._dp,.25_dp])
    call require(all(arr%status == qf_ok),'elemental ragged queries')
    call close_to(arr(2)%variance,.27_dp,'linear in total variance, not IV')
    point = evaluate_surface_for_strike(surface,1.5_dp,102._dp,102._dp)
    call close_to(point%variance,.27_dp,'forward moneyness query')
    point = evaluate_surface_for_strike(surface,1.5_dp,102._dp)
    call require(point%status == qf_invalid,'forward required')
    point = evaluate_surface(surface,1.5_dp,.25_dp)
    call require(point%status == vol_outside_grid,'no extrapolation beyond common range')
    cal = check_surface_calendar(surface)
    call require(cal%status == qf_ok,'calendar status')
    call require(cal%tested_pairs == 1 .and. cal%uncovered_pairs == 1,'calendar coverage')
    call require(cal%test_points == 4 .and. cal%violations == 3,'calendar knots on overlap')
    bf = check_smile_butterfly(slices(1),subdivisions=1)
    call require(bf%status == qf_ok .and. bf%butterfly_violations == 1,'identified concave butterfly')
    call require(bf%spread_violations > 0,'identified inadmissible call slopes')
    bf = check_smile_butterfly(slices(2))
    call require(bf%status == qf_ok .and. bf%tested_spreads == 16,'butterfly sample count')
    call require(bf%butterfly_violations == 0 .and. bf%spread_violations == 0,'flat-vol control')

    ! All quoted knots pass, yet a nearby interpolated spread loses convexity.
    call make_smile(1._dp,[80._dp,90._dp,100._dp,110._dp,120._dp],[.15_dp,.15_dp,.15_dp,.18_dp,.18_dp], &
        axis_strike,other,status)
    call require(status == qf_ok,'interior butterfly witness')
    bf = check_smile_butterfly(other)
    call require(bf%status == qf_invalid,'strike smile requires a forward for the check')
    bf = check_smile_butterfly(other,100._dp,subdivisions=1)
    call require(bf%status == qf_ok .and. bf%butterfly_violations == 0,'knots alone miss the interior violation')
    bf = check_smile_butterfly(other,100._dp)
    call require(bf%status == qf_ok .and. bf%butterfly_violations > 0,'subdivision finds the interior violation')

    bs = bsm_price_greeks([qf_put,qf_put,qf_call],100._dp,[90._dp,100._dp,110._dp],.5_dp, &
        .025_dp,.01_dp,[.23_dp,.21_dp,.19_dp])
    quotes = bs%price
    ivs = bsm_implied_vol([qf_put,qf_put,qf_call],100._dp,[90._dp,100._dp,110._dp],.5_dp,.025_dp,.01_dp,quotes)
    call require(all(ivs%status == qf_ok),'elemental implied vol')
    call calibrate_smile_bsm(100._dp,.5_dp,.025_dp,.01_dp,[qf_put,qf_put,qf_call],[90._dp,100._dp,110._dp], &
        quotes,axis_log_moneyness,other,row_status,status)
    call require(status == qf_ok .and. all(row_status == qf_ok),'build from option quotes')
    point = evaluate_smile(other,log(100._dp/(100._dp*exp((.025_dp-.01_dp)*.5_dp))))
    call close_to(point%volatility,.21_dp,'recovered node')
    quotes(2) = -1
    call calibrate_smile_bsm(100._dp,.5_dp,.025_dp,.01_dp,[qf_put,qf_put,qf_call],[90._dp,100._dp,110._dp], &
        quotes,axis_strike,other,row_status,status)
    call require(status == vol_bad_quotes .and. row_status(2) == qf_outside_bounds,'bad quote reported')
    point = evaluate_smile(other,100._dp)
    call require(point%status == qf_invalid,'failed build cleared prior data')
    call make_smile(1._dp,[1._dp,1._dp],[.2_dp,.2_dp],axis_strike,other,status)
    call require(status == qf_invalid,'duplicate strike rejected')
    call make_surface(slices(3:1:-1),surface,status)
    call require(status == qf_invalid,'unordered expiry rejected')
    call make_surface(slices(1:1),surface,status)
    call require(status == qf_ok,'single expiry allowed')
    point = evaluate_surface(surface,0._dp,0._dp)
    call close_to(point%variance,0._dp,'zero-time anchor')
    call close_to(point%volatility,.6_dp,'zero-time limiting vol')
    print '(a,i0,a)', 'Surface: ',rows,' QuantLib comparisons; calibration, array, extrapolation and arbitrage tests passed.'
contains
    subroutine require(ok,context)
        logical, intent(in) :: ok
        character(*), intent(in) :: context
        if (ok) return
        write(error_unit,'(a)') context
        stop 1
    end subroutine require
    subroutine close_to(got,want,context)
        real(dp), intent(in) :: got,want
        character(*), intent(in) :: context
        if (abs(got-want) <= 3e-13_dp) return
        write(error_unit,*) 'Got, expected:',got,want
        call require(.false.,context)
    end subroutine close_to
end program test_surface
