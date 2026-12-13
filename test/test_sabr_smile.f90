program test_sabr_smile
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,black_price
    use qf_sabr, only: sabr_parameters
    use qf_sabr_smile, only: sabr_fit_result,fit_sabr_smile,sabr_lognormal_vol
    implicit none
    real(dp), parameter :: f=100._dp,t=.75_dp
    real(dp), parameter :: k(*)=[85._dp,90._dp,95._dp,100._dp,105._dp,110._dp,115._dp]
    real(dp), parameter :: vol(*)=[.2809393583619725_dp,.2668271602709667_dp,.2541375537525753_dp, &
        .242940984375_dp,.2333221412005478_dp,.2253533645198562_dp,.2190625513032226_dp]
    type(sabr_parameters), parameter :: base=sabr_parameters(2.4_dp,.5_dp,.65_dp,-.45_dp)
    type(sabr_fit_result) :: fit
    type(sabr_parameters) :: z
    real(dp) :: butterfly,alt(3),v
    real(dp), parameter :: deep(*)=[10._dp,15._dp,20._dp]
    call must(maxval(abs(sabr_lognormal_vol(f,k,t,base)-vol))<3.e-14_dp,'Hagan fixture')
    fit=fit_sabr_smile(f,t,.5_dp,k,vol)
    call must(fit%status==qf_ok.and.fit%rank==3.and..not.fit%at_bound,'Exact fit status')
    call must(abs(fit%model%alpha-2.4_dp)<1.e-8_dp,'Fitted alpha')
    call must(abs(fit%model%nu-.65_dp)<1.e-8_dp.and.abs(fit%model%rho+.45_dp)<1.e-8_dp,'Fitted nu and rho')
    fit=fit_sabr_smile(f,t,.25_dp,k,vol)
    call must(fit%status==qf_ok.and.fit%rms<4.2e-5_dp.and.fit%rms>4.e-5_dp,'Alternate beta has low but nonzero error')
    fit=fit_sabr_smile(f,t,.75_dp,k,vol,vega_weighted=.true.)
    call must(fit%status==qf_ok.and.fit%weighted_rms<5.e-5_dp,'Vega-weighted fixed beta')
    z=sabr_parameters(base%alpha*sqrt(2._dp),base%beta,base%nu,base%rho)
    call must(maxval(abs(sabr_lognormal_vol(f,k,t,base)-sabr_lognormal_vol(2*f,2*k,t,z)))<2.e-14_dp, &
        'Rescale strikes and alpha without changing IV')
    v=sabr_lognormal_vol(f,f+spacing(f),t,base)
    call must(abs(v-vol(4))<1.e-14_dp,'Near ATM stable')
    v=sabr_lognormal_vol(f,f,t,sabr_parameters(.23_dp,1._dp,0._dp,0._dp))
    call must(abs(v-.23_dp)<1.e-15_dp,'Lognormal constant-vol limit')
    z=sabr_parameters(2.4_dp,.5_dp,1.2_dp,-.6_dp)
    alt=black_price(qf_call,f,deep,1._dp,sqrt(2._dp)*sabr_lognormal_vol(f,deep,2._dp,z))
    butterfly=alt(1)-2*alt(2)+alt(3)
    call must(abs(butterfly+.07164895_dp)<1.e-7_dp,'Wing stress reveals a negative butterfly')
    call must(ieee_is_nan(sabr_lognormal_vol(f,-1._dp,t,base)),'Reject negative strike')
    fit=fit_sabr_smile(f,t,.5_dp,k(7:1:-1),vol(7:1:-1))
    call must(fit%status==qf_invalid,'Reject unsorted strike strip')
    print '(a,f12.8)','SABR smile, calibration and low-strike butterfly checks passed: ',butterfly
contains
    subroutine must(ok,label)
        logical,intent(in) :: ok
        character(*),intent(in) :: label
        if (.not.ok) error stop label
    end subroutine
end program
