program test_noarb_sabr_calibration
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_put,qf_call
    use qf_sabr, only: sabr_parameters
    use qf_sabr_smile, only: sabr_fit_result
    use qf_noarb_sabr
    use qf_noarb_sabr_calibration
    implicit none
    type(noarb_sabr_table) :: table,empty_table
    type(noarb_sabr_smile) :: truth,fitted
    type(noarb_sabr_quote) :: q(9),ref(3),holdout(3)
    type(sabr_fit_result) :: fit
    real(dp),parameter :: f=100._dp,t=2._dp,beta=.35_dp
    real(dp),parameter :: k(*)=[60._dp,70._dp,80._dp,90._dp,100._dp,110._dp,120._dp,130._dp,140._dp]
    real(dp),parameter :: wing(*)=[15._dp,35._dp,165._dp]
    real(dp) :: a,b,vol(9)
    integer :: st

    a=noarb_sabr_iv_rms(f,1._dp,[60._dp,f],[.2_dp,.2_dp],[.22_dp,.201_dp])
    b=noarb_sabr_iv_rms(f,1._dp,[60._dp,f],[.2_dp,.2_dp],[.202_dp,.203_dp])
    if (abs(a-.005000381484194_dp)>5.e-14_dp.or.abs(b-.004208530817490_dp)>5.e-14_dp.or.a<=b) &
        error stop 'QuantLib quote vega RMS and candidate ordering'
    a=noarb_sabr_iv_rms(f,1._dp,[f],[.2_dp],[.22_dp])
    if (abs(a-.02_dp)>1.e-15_dp) error stop 'Single-quote RMS'

    call load_noarb_sabr_table('data/noarb_sabr_absorption.txt',table,st)
    if (st/=qf_ok) error stop 'SABR absorption counts are missing'
    truth=make_noarb_sabr_smile(table,f,t,sabr_parameters(.4_dp*f**(1-beta),beta,.8_dp,-.6_dp))
    q=noarb_sabr_price(truth,merge(qf_put,qf_call,k<f),k,1._dp)
    if (any(q%iv_status/=qf_ok)) error stop 'Synthetic input IVs are unavailable'
    vol=q%implied_vol
    fit=fit_noarb_sabr_smile(table,f,t,beta,k,vol)
    if (fit%status/=qf_ok.or.fit%rank/=3.or..not.fit%at_bound) error stop 'Boundary fit failed'
    if (fit%weighted_rms>1.e-8_dp) error stop 'Recovery RMS'
    if (abs(fit%weighted_rms-noarb_sabr_iv_rms(f,t,k,vol, &
            vols_at_fit(table,fit,k)))>1.e-15_dp) error stop 'Reported RMS'
    fitted=make_noarb_sabr_smile(table,f,t,fit%model)
    holdout=noarb_sabr_price(fitted,merge(qf_put,qf_call,wing<f),wing,.97_dp,.false.)
    ref=noarb_sabr_price(truth,merge(qf_put,qf_call,wing<f),wing,.97_dp,.false.)
    if (any(holdout%status/=qf_ok).or.maxval(abs(holdout%price-ref%price))>1.e-6_dp) &
        error stop 'Direct held-out premiums'
    fit=fit_noarb_sabr_smile(table,f,t,1._dp,k,vol)
    if (fit%status/=qf_invalid) error stop 'Unsupported beta'
    fit=fit_noarb_sabr_smile(table,f,t,beta,k(9:1:-1),vol)
    if (fit%status/=qf_invalid) error stop 'Unsorted strikes'
    fit=fit_noarb_sabr_smile(empty_table,f,t,beta,k,vol)
    if (fit%status/=qf_no_convergence) error stop 'Do not fall back to Hagan when a density is unavailable'
    print '(a)','No-arbitrage SABR calibration: QuantLib weights, boundary, wing premiums and rejection passed.'
contains
    pure function vols_at_fit(tab,sol,strikes) result(v)
        type(noarb_sabr_table), intent(in) :: tab
        type(sabr_fit_result), intent(in) :: sol
        real(dp), intent(in) :: strikes(:)
        type(noarb_sabr_quote) :: z(size(strikes))
        real(dp) :: v(size(strikes))
        z=noarb_sabr_price(make_noarb_sabr_smile(tab,f,t,sol%model),merge(qf_put,qf_call,strikes<f),strikes,1._dp)
        v=z%implied_vol
    end function
end program
