program test_one_cash_calibration
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_cash_calibration, only: one_cash_model,one_cash_fit,cash_calibration_quote,fit_one_cash_model, &
        one_cash_european,reprice_one_cash_fd
    use qf_cash_calibration_demo, only: one_cash_demo_result,one_cash_roundtrip
    use qf_fd, only: fd_result
    implicit none
    type(one_cash_demo_result) :: out
    type(cash_calibration_quote) :: q(3)
    type(one_cash_fit) :: bad
    type(one_cash_model) :: m
    type(fd_result) :: strips(2)
    real(dp) :: v(3),errs(2),continuity
    integer :: side

    out=one_cash_roundtrip()
    if (out%status/=qf_ok) error stop 'cash calibration round-trip did not finish'
    if (any(out%fit%counts/=[4,8,4])) error stop 'unexpected data allocation'
    if (any(out%fit%at_bound)) error stop 'unexpected volatility bound'
    if (maxval(out%fit%rms)>5.e-7_dp) error stop 'training target recovery'
    m=out%fit%model
    v=[m%core_vol,m%wing_vol,m%post_vol]
    if (maxval(abs(v-[.19_dp,.54_dp,.27_dp]))>1.e-6_dp) error stop 'known parameters not recovered'
    if (maxval(abs(out%analytic-out%quotes%price))>5.e-7_dp) error stop 'independent held-out pricing'
    errs=[maxval(abs(out%fd-out%quotes%price)),maxval(abs(out%fd_refined-out%quotes%price))]
    if (errs(2)>6.e-4_dp .or. errs(2)>=.8_dp*errs(1)) error stop 'refined PDE did not recover held-out prices'
    if (out%cash_identity_error>1.e-12_dp) error stop 'exact exercise-date cash identities'
    if (out%wrong_convention_rms<.5_dp) error stop 'wrong convention control unexpectedly fit'
    do side=qf_call,qf_put,-2
        continuity=one_cash_european(m,side,100._dp,m%ex_date+1.e-8_dp)-one_cash_european(m,side,100._dp,m%ex_date)
        if (abs(continuity)>1.e-6_dp) error stop 'post-event diffusion did not approach post-event settlement'
    end do
    strips=reprice_one_cash_fd(m,[qf_call,qf_put],[100._dp,100._dp],.75_dp,720,1000)
    if (any(strips%status/=qf_ok)) error stop 'public FD strip did not price both rights'
    if (abs(strips(1)%price-out%analytic(11))>.0015_dp) error stop 'consistent single and strip results'
    q=[cash_calibration_quote(qf_call,100._dp,.08_dp,3._dp,.false.), &
        cash_calibration_quote(qf_call,100._dp,.25_dp,3._dp,.false.), &
        cash_calibration_quote(qf_call,100._dp,.25_dp,3._dp,.false.)]
    bad=fit_one_cash_model(m,q)
    if (bad%status/=qf_invalid) error stop 'cannot fit absent post-drop quotes'
    q(3)%t=.75_dp
    q(3)%before_cash=.true.
    bad=fit_one_cash_model(m,q)
    if (bad%status/=qf_invalid) error stop 'before-cash label accepted away from ex-date'
    m%cash=-1
    if (.not. ieee_is_nan(one_cash_european(m,qf_call,100._dp,.75_dp))) error stop 'bad model must not price'
    print '(a)','One-cash surface fit: independent held-out prices, PDE refinement, cash jump and validation passed.'
end program
