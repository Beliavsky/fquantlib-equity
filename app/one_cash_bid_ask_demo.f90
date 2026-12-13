program one_cash_bid_ask_demo
    use qf_equity, only: qf_ok
    use qf_cash_calibration_demo, only: one_cash_band_demo_result,one_cash_band_roundtrip
    implicit none
    type(one_cash_band_demo_result) :: r
    integer :: j
    r=one_cash_band_roundtrip()
    if (r%fit%status/=qf_ok .or. r%wide%status/=qf_ok .or. r%conflict%status/=qf_ok) error stop 'fit failed'
    print '(a)', 'Stage        Narrow fit         Wide fit'
    do j=1,3
        print '(i4,2(3x,f8.5,1x,f8.5))',j,r%fit%vol_low(j),r%fit%vol_high(j),r%wide%vol_low(j),r%wide%vol_high(j)
    end do
    print '(a,f9.5)', 'Conflicting first-stage quote: widening per side ',r%conflict%widening(1)
    print '(a,i0,a,i0)', 'Holdout within spread: ',count(r%holdout%miss==0 .and. r%holdout%status==qf_ok), &
        ' of ',size(r%holdout)
    print '(a,f9.5)', 'Deliberately shifted holdout: miss ',r%bad_holdout%miss
end program
