program test_equity
    use iso_fortran_env, only: error_unit, iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan, ieee_value, ieee_quiet_nan
    use qf_equity
    implicit none
    type(bsm_result) :: g, h, gp, gm, gs(3)
    type(iv_result) :: iv, ivs(3)
    real(dp) :: s,k,t,r,q,vol,ref(7),market_price(3),nan
    integer :: u, ios, n, nv, side
    character(500) :: header

    n = 0
    nv = 0
    open(newunit=u,file='fixtures/quantlib_1_41.csv',action='read',status='old')
    read(u,'(a)') header
    do
        read(u,*,iostat=ios) side,s,k,t,r,q,vol,ref
        if (ios == iostat_end) exit
        call require(ios == 0,'fixture parse')
        n = n+1
        g = bsm_price_greeks(side,s,k,t,r,q,vol)
        call require(g%status == qf_ok,'fixture status')
        call close_to(g%price,ref(1),4e-12_dp,2e-11_dp,'price')
        call close_to(g%delta,ref(2),2e-12_dp,2e-11_dp,'delta')
        call close_to(g%gamma,ref(3),2e-12_dp,2e-11_dp,'gamma')
        call close_to(g%vega,ref(4),2e-12_dp,2e-11_dp,'vega')
        call close_to(g%theta,ref(5),5e-11_dp,2e-11_dp,'theta')
        call close_to(g%rho,ref(6),4e-12_dp,2e-11_dp,'rho')
        if (ref(7) > 0) then
            iv = bsm_implied_vol(side,s,k,t,r,q,ref(1))
            call require(iv%status == qf_ok,'IV status')
            call close_to(iv%vol,ref(7),1e-8_dp,0.0_dp,'IV')
            call close_to(iv%price_error,0.0_dp,5e-12_dp,0.0_dp,'repricing')
            nv = nv+1
        end if
    end do
    close(u)
    call require(n == 208 .and. nv > 180,'reference coverage')

    g = bsm_price_greeks(qf_call,100._dp,105._dp,0.8_dp,0.04_dp,0.02_dp,0.27_dp)
    h = bsm_price_greeks(qf_put,100._dp,105._dp,0.8_dp,0.04_dp,0.02_dp,0.27_dp)
    call close_to(g%price-h%price,100*exp(-0.02_dp*0.8_dp)-105*exp(-0.04_dp*0.8_dp),5e-14_dp,0._dp,'parity')
    gp = bsm_price_greeks(qf_call,100.001_dp,105._dp,0.8_dp,0.04_dp,0.02_dp,0.27_dp)
    gm = bsm_price_greeks(qf_call,99.999_dp,105._dp,0.8_dp,0.04_dp,0.02_dp,0.27_dp)
    call close_to(g%delta,(gp%price-gm%price)/0.002_dp,2e-9_dp,0._dp,'FD delta')
    call close_to(g%gamma,(gp%delta-gm%delta)/0.002_dp,2e-9_dp,0._dp,'FD gamma')
    gp = bsm_price_greeks(qf_call,100._dp,105._dp,0.8_dp,0.04_dp,0.02_dp,0.270001_dp)
    gm = bsm_price_greeks(qf_call,100._dp,105._dp,0.8_dp,0.04_dp,0.02_dp,0.269999_dp)
    call close_to(g%vega,(gp%price-gm%price)/0.000002_dp,1e-8_dp,0._dp,'FD vega')
    gp = bsm_price_greeks(qf_call,100._dp,105._dp,0.800001_dp,0.04_dp,0.02_dp,0.27_dp)
    gm = bsm_price_greeks(qf_call,100._dp,105._dp,0.799999_dp,0.04_dp,0.02_dp,0.27_dp)
    call close_to(g%theta,(gm%price-gp%price)/0.000002_dp,1e-8_dp,0._dp,'FD theta')
    gp = bsm_price_greeks(qf_call,100._dp,105._dp,0.8_dp,0.040001_dp,0.02_dp,0.27_dp)
    gm = bsm_price_greeks(qf_call,100._dp,105._dp,0.8_dp,0.039999_dp,0.02_dp,0.27_dp)
    call close_to(g%rho,(gp%price-gm%price)/0.000002_dp,1e-8_dp,0._dp,'FD rho')

    ! Independent arbitrary-precision Black prices (mpmath, evaluated at 180 decimal digits).
    call close_to(black_price(qf_call,100._dp,175._dp,1._dp,0.07_dp), &
        7.310629594165133986e-16_dp,0._dp,5e-13_dp,'deep tail')
    call close_to(black_price(qf_call,100._dp,200._dp,1._dp,0.03_dp), &
        3.780086947115212074e-119_dp,0._dp,5e-12_dp,'deep tail 2')
    call close_to(black_price(qf_put,100._dp,100._dp,1._dp,1e-12_dp), &
        3.989422804014326779e-11_dp,0._dp,5e-15_dp,'tiny ATM')
    call close_to(black_price(qf_call,100._dp,100.0000001_dp,1._dp,1e-9_dp), &
        8.331548012774516513e-9_dp,0._dp,1e-12_dp,'tiny near ATM')
    iv = bsm_implied_vol(qf_call,100._dp,175._dp,1._dp,0._dp,0._dp,7.310629594165133986e-16_dp)
    call require(iv%status == qf_ill_conditioned,'low-vega quote')
    call close_to(iv%vol,0.07_dp,1e-13_dp,0._dp,'deep-tail IV')
    iv = bsm_implied_vol(qf_call,100._dp,100._dp,1._dp,0._dp,0._dp,3.989422804014326779e-11_dp)
    call require(iv%status == qf_ok,'tiny ATM status')
    call close_to(iv%vol,1e-12_dp,0._dp,1e-13_dp,'tiny ATM IV')
    g = bsm_price_greeks(qf_put,100._dp,110._dp,0._dp,0.02_dp,0.01_dp,0.2_dp)
    call require(g%status == qf_ok .and. g%price == 10 .and. ieee_is_nan(g%delta),'expiration')
    g = bsm_price_greeks(qf_put,100._dp,110._dp,1._dp,0._dp,0._dp,0._dp)
    call require(g%status == qf_ok .and. g%price == 10 .and. ieee_is_nan(g%vega),'zero volatility')
    iv = bsm_implied_vol(qf_put,100._dp,110._dp,0._dp,0._dp,0._dp,10._dp)
    call require(iv%status == qf_expired,'expired IV')
    iv = bsm_implied_vol(qf_put,100._dp,110._dp,1._dp,0._dp,0._dp,10._dp)
    call require(iv%status == qf_at_lower .and. iv%vol == 0,'lower bound')
    iv = bsm_implied_vol(qf_put,100._dp,110._dp,1._dp,0._dp,0._dp,110._dp)
    call require(iv%status == qf_at_upper .and. ieee_is_nan(iv%vol),'upper bound')
    iv = bsm_implied_vol(qf_put,100._dp,110._dp,1._dp,0._dp,0._dp,9._dp)
    call require(iv%status == qf_outside_bounds,'outside lower bound')
    iv = bsm_implied_vol(qf_put,100._dp,110._dp,1._dp,0._dp,0._dp,111._dp)
    call require(iv%status == qf_outside_bounds,'outside upper bound')
    nan = ieee_value(0._dp,ieee_quiet_nan)
    iv = bsm_implied_vol(qf_put,100._dp,110._dp,1._dp,0._dp,0._dp,nan)
    call require(iv%status == qf_invalid,'non-finite quote')
    g = bsm_price_greeks(qf_call,0._dp,100._dp,1._dp,0._dp,0._dp,0.2_dp)
    call require(g%status == qf_invalid,'invalid spot')
    market_price = [black_price(qf_call,100._dp,100._dp,1._dp,0.2_dp), &
        black_price(qf_put,100._dp,105._dp,1._dp,0.3_dp), -1._dp]
    call bsm_chain([qf_call,qf_put,qf_call],100._dp,[100._dp,105._dp,90._dp],1._dp,0._dp,0._dp,market_price,ivs,gs)
    call require(all(ivs%status == [qf_ok,qf_ok,qf_outside_bounds]),'batch statuses')
    call close_to(ivs(1)%vol,0.2_dp,1e-13_dp,0._dp,'batch call')
    call close_to(ivs(2)%vol,0.3_dp,1e-13_dp,0._dp,'batch put')
    print '(a,i0,a,i0,a)', 'Prices and Greeks: ',n,' QuantLib cases; implied vol: ',nv,' cases; edge tests passed.'
contains
    subroutine require(ok,context)
        logical, intent(in) :: ok
        character(*), intent(in) :: context
        if (ok) return
        write(error_unit,'(a,i0,2a)') 'Failure at fixture ',n,': ',context
        stop 1
    end subroutine require
    subroutine close_to(got,want,atol,rtol,context)
        real(dp), intent(in) :: got,want,atol,rtol
        character(*), intent(in) :: context
        if (abs(got-want) <= atol+rtol*abs(want)) return
        write(error_unit,'(a,2(1x,es24.16e3))') 'Got, expected:',got,want
        call require(.false.,context)
    end subroutine close_to
end program test_equity
