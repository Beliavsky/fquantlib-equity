program test_essvi_wing_query
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_ssvi, only: essvi_fit_result
    use qf_dupire, only: dupire_result,dupire_outside_domain,dupire_time_knot,essvi_local_vol,essvi_wing_local_vol
    implicit none
    real(dp), parameter :: times(3)=[.4_dp,.8_dp,1.3_dp],lo(3)=[-.12_dp,-.09_dp,-.10_dp], &
        hi(3)=[.13_dp,.11_dp,.15_dp],cap=1.25_dp
    type(essvi_fit_result) :: fit
    type(dupire_result) :: out,reference
    real(dp) :: k,t
    integer :: j,sign
    logical :: wing

    fit%status=qf_ok
    fit%theta=[.032_dp,.061_dp,.092_dp]
    fit%rho=[-.44_dp,-.44_dp,-.44_dp]
    fit%eta=.55_dp
    fit%gamma=.23_dp
    reference=essvi_local_vol(fit,times,lo,hi,.6_dp,.01_dp)
    call essvi_wing_local_vol(fit,times,lo,hi,.6_dp,.01_dp,cap,out,wing)
    if (out%status/=qf_ok .or. wing .or. out%volatility/=reference%volatility) error stop 'in-domain unchanged'
    do j=0,4
        t=.3_dp*j
        do sign=-1,1,2
            k=sign*.92_dp
            reference=essvi_local_vol(fit,times,lo,hi,t,k,short_end_clock=0._dp)
            if (reference%status/=dupire_outside_domain) error stop 'legacy query must reject wing'
            reference=essvi_local_vol(fit,times,spread(-cap,1,3),spread(cap,1,3),t,k,short_end_clock=0._dp)
            call essvi_wing_local_vol(fit,times,lo,hi,t,k,cap,out,wing,short_end_clock=0._dp)
            if (out%status/=qf_ok .or. .not. wing) error stop 'capped analytic wing rejected'
            if (out%local_variance/=reference%local_variance .or. out%total_variance/=reference%total_variance) &
                error stop 'wing should evaluate same analytic smile'
            if (out%calendar_derivative<0 .or. out%density_factor<=0) error stop 'wing density or calendar'
        end do
    end do
    call essvi_wing_local_vol(fit,times,lo,hi,.6_dp,cap+.01_dp,cap,out,wing)
    if (out%status/=dupire_outside_domain .or. wing) error stop 'wing limit'
    call essvi_wing_local_vol(fit,times,lo,hi,.2_dp,.6_dp,cap,out,wing)
    if (out%status/=dupire_outside_domain .or. wing) error stop 'short end still opt-in'
    call essvi_wing_local_vol(fit,times,lo,hi,1.4_dp,.6_dp,cap,out,wing,short_end_clock=0._dp)
    if (out%status/=dupire_outside_domain .or. wing) error stop 'no long-end completion'
    call essvi_wing_local_vol(fit,times,lo,hi,times(2),.6_dp,cap,out,wing)
    if (out%status/=dupire_time_knot .or. wing) error stop 'interior knot choice preserved'
    call essvi_wing_local_vol(fit,times,lo,hi,times(2),.6_dp,cap,out,wing,knot_side=1)
    if (out%status/=qf_ok .or. .not. wing .or. out%time_side/=1) error stop 'wing knot derivative'
    call essvi_wing_local_vol(fit,times,lo,hi,.6_dp,.6_dp,ieee_value(0._dp,ieee_quiet_nan),out,wing)
    if (out%status/=qf_invalid .or. wing) error stop 'invalid wing limit'
    fit%theta(2)=.012_dp
    call essvi_wing_local_vol(fit,times,lo,hi,.6_dp,.6_dp,cap,out,wing)
    if (out%status==qf_ok .or. wing) error stop 'nonmonotone fit must not pass by widening'
    print '(a)','eSSVI wings: opt-in, analytic equality, domain, time knots and invalid fits passed.'
end program
