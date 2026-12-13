program smile_surface
    use qf_equity, only: dp, qf_ok, qf_put, qf_call, bsm_result, bsm_price_greeks, black_price
    use qf_surface
    implicit none
    real(dp), parameter :: s = 100._dp, r = .04_dp, q = .015_dp
    real(dp), parameter :: times(2) = [.25_dp,1._dp], k(5) = [85._dp,95._dp,100._dp,110._dp,120._dp]
    real(dp), parameter :: nodes(5,2) = reshape([.24_dp,.215_dp,.205_dp,.20_dp,.205_dp, &
                                               .25_dp,.225_dp,.215_dp,.21_dp,.215_dp],[5,2])
    type(smile_slice) :: smiles(2)
    type(variance_surface) :: surface
    type(vol_point) :: point
    type(bsm_result) :: prices(5)
    type(butterfly_report) :: bf
    type(calendar_report) :: cal
    real(dp) :: f,t
    integer :: j, side(size(k)), row_status(size(k)), status

    do j = 1,2
        t = times(j)
        f = s*exp((r-q)*t)
        side = merge(qf_put,qf_call,k < f)
        prices = bsm_price_greeks(side,s,k,t,r,q,nodes(:,j))
        call calibrate_smile_bsm(s,t,r,q,side,k,prices%price,axis_log_moneyness,smiles(j),row_status,status)
        if (status /= qf_ok) error stop 'could not calibrate demo smile'
        bf = check_smile_butterfly(smiles(j))
        print '(a,f5.2,a,i0,a,i0)', 'Smile ',t,' y: spread violations ',bf%spread_violations, &
            ', butterfly violations ',bf%butterfly_violations
    end do
    call make_surface(smiles,surface,status)
    if (status /= qf_ok) error stop 'could not build demo surface'
    cal = check_surface_calendar(surface)
    print '(a,i0,a,i0)', 'Calendar violations: ',cal%violations,' of ',cal%test_points
    t = .5_dp
    f = s*exp((r-q)*t)
    point = evaluate_surface_for_strike(surface,t,105._dp,f)
    if (point%status /= qf_ok) error stop 'could not query demo surface'
    print '(a,f9.6,a,f9.6,a,f9.6)', 'Interpolated IV: ',point%volatility,', variance: ',point%variance, &
        ', call price: ',black_price(qf_call,f,105._dp,exp(-r*t),sqrt(point%variance))
end program smile_surface
