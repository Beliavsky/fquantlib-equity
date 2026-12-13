program test_bjerksund
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,black_price
    use qf_bjerksund
    implicit none
    integer :: unit,rc,n,side,near_boundary,branches(4)
    real(dp) :: s,k,t,r,q,v,baw,ref,worst
    type(bjerksund_result) :: a,b,vec(2)

    open(newunit=unit,file='fixtures/american_approx_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    n = 0
    worst = 0
    branches = 0
    do
        read(unit,*,iostat=rc) side,s,k,t,r,q,v,baw,near_boundary,ref
        if (rc == iostat_end) exit
        if (rc /= 0) error stop 'bad Bjerksund fixture row'
        n = n+1
        a = bjerksund_price(side,s,k,t,r,q,v)
        if (a%status /= qf_ok .or. abs(a%price-ref) > 1.e-9_dp) then
            print *, 'Bjerksund mismatch',n,[s,k,t,r,q,v],a%status,a%price,ref
            error stop 'QuantLib comparison failed'
        end if
        worst = max(worst,abs(a%price-ref))
        branches(a%branch) = branches(a%branch)+1
    end do
    close(unit)
    if (n /= 272 .or. any(branches(:3)==0)) error stop 'incomplete Bjerksund fixture coverage'

    a = bjerksund_price(qf_put,90._dp,100._dp,1._dp,.05_dp,.025_dp,.25_dp)
    b = bjerksund_price(qf_call,100._dp,90._dp,1._dp,.025_dp,.05_dp,.25_dp)
    if (a%status/=qf_ok .or. b%status/=qf_ok .or. a%branch/=bs_continue) error stop 'put/call symmetry statuses'
    if (abs(a%price-b%price)>2.e-12_dp) error stop 'put/call symmetry value'
    if (abs(a%trigger_spot*b%trigger_spot-9000)>1.e-8_dp) error stop 'put trigger must be in original spot units'
    vec = bjerksund_price(qf_call,[.995_dp,1.005_dp]*b%trigger_spot,90._dp,1._dp,.025_dp,.05_dp,.25_dp)
    if (any(vec%status/=qf_ok) .or. any(vec%branch/=[bs_continue,bs_exercise])) error stop 'BS boundary sides'
    vec = bjerksund_price(qf_put,[55._dp,100._dp],100._dp,4._dp,.05_dp,.10_dp,0._dp)
    if (any(vec%status/=qf_ok) .or. any(vec%branch/=bs_deterministic)) error stop 'exact zero-vol wrapper status'
    if (abs(vec(1)%price-45.45454545454545_dp)>1.e-10_dp) error stop 'interior exercise time missed'
    if (any(.not. ieee_is_nan(vec%trigger_spot))) error stop 'fake deterministic trigger'
    a = bjerksund_price(qf_call,110._dp,100._dp,0._dp,.01_dp,.02_dp,.20_dp)
    if (a%status/=qf_ok .or. a%price/=10) error stop 'expiry limit'
    a = bjerksund_price(qf_put,100._dp,110._dp,1._dp,0._dp,.04_dp,.22_dp)
    if (a%status/=qf_ok .or. a%branch/=bs_european) error stop 'zero-rate put limit'
    if (abs(a%price-black_price(qf_put,100*exp(-.04_dp),110._dp,1._dp,.22_dp))>1.e-12_dp) error stop 'limit price'
    a = bjerksund_price(qf_put,100._dp,100._dp,1._dp,-.01_dp,.02_dp,.2_dp)
    if (a%status/=bs_negative_rate .or. .not. ieee_is_nan(a%price)) error stop 'negative rate silently used'
    a = bjerksund_price(qf_put,100._dp,100._dp,1._dp,.01_dp,.02_dp,1.e-9_dp)
    if (a%status/=bs_small_variance .or. .not. ieee_is_nan(a%price)) error stop 'tiny variance silently used'
    a = bjerksund_price(qf_call,100._dp,100._dp,1._dp,0._dp,.50_dp,.01_dp)
    if (a%status/=bs_formula_unavailable .or. .not. ieee_is_nan(a%price)) error stop 'unsafe formula produced a price'
    print '(a,i0,a,es12.4)', 'QuantLib 1.41 Bjerksund–Stensland: ',n,' prices matched. Maximum absolute difference ',worst
end program test_bjerksund
