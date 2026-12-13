program test_heston_angled
    use iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,black_price
    use qf_heston, only: heston_parameters,heston_result,heston_angled_select,heston_angled_price, &
        heston_angled_price_strip,heston_price_strip
    implicit none
    type(heston_parameters) :: p
    type(heston_result) :: a(9),b(9),one
    integer, parameter :: sides(9)=[qf_call,qf_put,qf_call,qf_put,qf_call,qf_put,qf_call,qf_put,0]
    real(dp) :: strikes(9)
    integer :: tilts(9),fall,j,fourier_fall
    integer(int64) :: evals,other
    logical :: asym
    p=heston_parameters(.04_dp,1.2_dp,.04_dp,.55_dp,-.65_dp)
    strikes(:8)=100*exp(-[-.10_dp,-.10_dp,-.03_dp,-.03_dp,0._dp,0._dp,.03_dp,.03_dp])
    strikes(9)=100
    call heston_angled_price_strip(sides,100._dp,strikes,.10_dp,0._dp,0._dp,p,a,evals,fall, &
                                    1.e-10_dp,tilt=tilts,used_asymptotic=asym)
    if (any(a(:8)%status/=qf_ok).or.a(9)%status/=qf_invalid.or.asym.or.fall/=0) error stop 'explicit status'
    if (any(tilts/=[-1,-1,0,0,0,0,1,1,0])) error stop 'contour branch'
    call heston_price_strip(sides,100._dp,strikes,.10_dp,0._dp,0._dp,p,b,other,fourier_fall, &
                             1.e-11_dp,fast_quadrature=.true.)
    if (any(b(:8)%status/=qf_ok).or.maxval(abs(a(:8)%price-b(:8)%price))>5.e-9_dp) error stop 'Fourier agreement'
    do j=1,8,2
        if (abs(a(j)%price-a(j+1)%price-(100-strikes(j)))>1.e-12_dp) error stop 'parity'
    end do
    p=heston_parameters(.02_dp,1._dp,.02_dp,1._dp,-.9_dp)
    if (any(heston_angled_select([.1499_dp,.1500_dp],p)).or..not.heston_angled_select(.1501_dp,p)) &
        error stop 'optimal switch'
    call heston_angled_price_strip(sides,100._dp,strikes,.1501_dp,0._dp,0._dp,p,a,evals,fall, &
                                    1.e-10_dp,automatic=.true.,used_asymptotic=asym)
    call heston_price_strip(sides,100._dp,strikes,.1501_dp,0._dp,0._dp,p,b,other,fourier_fall, &
                             1.e-11_dp,fast_quadrature=.true.)
    if (.not.asym.or.fall/=0.or.any(a(:8)%status/=qf_ok).or.any(b(:8)%status/=qf_ok)) error stop 'optimal status'
    if (maxval(abs(a(:8)%price-b(:8)%price))>5.e-9_dp) error stop 'optimal agreement'
    p=heston_parameters(.04_dp,1.2_dp,.04_dp,0._dp,-.65_dp)
    one=heston_angled_price(qf_call,100._dp,95._dp,.50_dp,0._dp,0._dp,p)
    if (one%status/=qf_ok.or.abs(one%price-black_price(qf_call,100._dp,95._dp,1._dp,sqrt(.02_dp)))>1.e-12_dp) &
        error stop 'deterministic variance'
    print '(a)', 'Angled Heston: contour signs, OptimalCV boundary, Fourier agreement, parity and deterministic variance passed.'
end program test_heston_angled
