program test_dupire_roundtrip
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_dupire_roundtrip, only: dupire_roundtrip_report,dupire_mixture_roundtrip,mixture_discount,mixture_forward
    implicit none
    real(dp), parameter :: exact_call(6)=[20.2295371486_dp,7.8245802707_dp,1.9596555794_dp, &
        24.4115685926_dp,12.2853616265_dp,4.5950184576_dp]
    type(dupire_roundtrip_report) :: result
    integer :: i,j
    real(dp) :: exact,t,k

    result=dupire_mixture_roundtrip()
    if (result%status/=qf_ok) error stop 'Dupire surface or local-vol repricing failed'
    do i=1,6
        j=2*i-1
        if (result%rows(j)%side/=qf_call .or. result%rows(j+1)%side/=qf_put) error stop 'missing call or put'
        t=result%rows(j)%expiry
        k=result%rows(j)%strike
        exact=exact_call(i)
        if (abs(result%rows(j)%reference-exact)>8.e-10_dp) error stop 'independently computed mixture call'
        if (abs(result%rows(j)%price(3)-exact)>1.5e-3_dp) error stop 'repriced call'
        exact=exact_call(i)-mixture_discount(t)*(mixture_forward(t)-k)
        if (abs(result%rows(j+1)%reference-exact)>8.e-10_dp) error stop 'independently computed mixture put'
        if (abs(result%rows(j+1)%price(3)-exact)>1.5e-3_dp) error stop 'repriced put'
    end do
    if (any(result%max_error(2:)>=result%max_error(:2))) error stop 'grid convergence'
    if (maxval(result%max_parity_error)>2.e-10_dp) error stop 'put-call parity'
    if (result%max_coarse_table_error<3*result%max_error(3)) error stop 'coefficient table refinement'
    if (result%max_coefficient_gap>1.e-4_dp) error stop 'known mixture coefficient recovery'
    write(*,'(a,3es13.4)') 'Dupire round-trip max price error 180/540/1080: ',result%max_error
    write(*,'(a,2es13.4)') 'Max price error with coarse coefficient table; max parity error: ', &
        result%max_coarse_table_error,maxval(result%max_parity_error)
end program test_dupire_roundtrip
