program test_baw
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,black_price
    use qf_baw
    implicit none
    integer :: unit,rc,n,side,near_boundary,branches(4)
    real(dp) :: s,k,t,r,q,v,ref,worst
    type(baw_result) :: out,a(3)
    open(newunit=unit,file='fixtures/baw_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    n = 0
    worst = 0
    branches = 0
    do
        read(unit,*,iostat=rc) side,s,k,t,r,q,v,ref,near_boundary
        if (rc == iostat_end) exit
        if (rc /= 0) error stop 'bad BAW fixture row'
        n = n+1
        out = baw_price(side,s,k,t,r,q,v)
        if (out%status /= qf_ok) then
            print *, 'BAW failed at case',n,[s,k,t,r,q,v],out%status
            error stop 'valid BAW price missing'
        end if
        if (abs(out%price-ref) > 1.e-8_dp) then
            print *, 'BAW mismatch at case',n,[s,k,t,r,q,v],out%price,ref
            error stop 'QuantLib comparison failed'
        end if
        worst = max(worst,abs(out%price-ref))
        branches(out%branch) = branches(out%branch)+1
    end do
    close(unit)
    if (n /= 272 .or. any(branches(:3)==0)) error stop 'incomplete BAW fixture coverage'
    a = baw_price(qf_put,[55._dp,100._dp,125._dp],100._dp,4._dp,.05_dp,.10_dp,0._dp)
    if (any(a%status/=qf_ok) .or. any(a%branch/=baw_deterministic)) error stop 'elemental deterministic limits'
    if (abs(a(1)%price-45.45454545454545_dp)>1.e-10_dp) error stop 'interior exercise time missed'
    if (any(.not. ieee_is_nan(a%critical_spot))) error stop 'fake deterministic price boundary'
    out = baw_price(qf_put,100._dp,110._dp,1._dp,0._dp,.04_dp,.22_dp)
    if (out%status/=qf_ok .or. out%branch/=baw_european) error stop 'zero-rate put limit failed'
    if (abs(out%price-black_price(qf_put,100*exp(-.04_dp),110._dp,1._dp,.22_dp))>1.e-12_dp) error stop 'limit price'
    out = baw_price(qf_put,100._dp,100._dp,1._dp,-.01_dp,.02_dp,.2_dp)
    if (out%status/=baw_negative_rate .or. .not. ieee_is_nan(out%price)) error stop 'negative rate silently used'
    out = baw_price(qf_put,100._dp,100._dp,1._dp,.01_dp,.02_dp,1.e-9_dp)
    if (out%status/=baw_small_variance .or. .not. ieee_is_nan(out%price)) error stop 'tiny variance silently used'
    out = baw_price(qf_call,100._dp,95._dp,0._dp,.01_dp,.02_dp,.2_dp)
    if (out%status/=qf_ok .or. out%price/=5._dp) error stop 'at-expiry payoff incorrect'
    out = baw_price(qf_call,100._dp,95._dp,1._dp,.01_dp,.02_dp,-.2_dp)
    if (out%status/=qf_invalid) error stop 'negative volatility accepted'
    print '(a,i0,a,es12.4)', 'QuantLib 1.41 BAW: ',n,' prices matched. Maximum absolute difference ',worst
end program test_baw
