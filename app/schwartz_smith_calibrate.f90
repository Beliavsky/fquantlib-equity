program schwartz_smith_calibrate
    use, intrinsic :: iso_fortran_env, only: input_unit
    use qf_equity, only: dp, qf_ok
    use qf_futures_spread, only: futures_spread_market
    use qf_schwartz_smith_fit
    implicit none
    type(ss_outright_quote), allocatable :: vol(:)
    type(ss_spread_quote), allocatable :: training(:), holdout(:)
    type(ss_fit_result) :: fit
    integer :: today, nv, ns, nh, i, ios
    real(dp) :: prediction

    read(input_unit,*,iostat=ios) today,nv,ns,nh
    if (ios /= 0) error stop 'expected today and counts of volatility, spread, and held-out rows'
    if (min(nv,ns) < 1 .or. nh < 0 .or. max(nv,ns,nh) > 10000) error stop 'invalid row counts'
    allocate(vol(nv),training(ns),holdout(nh))
    do i = 1,nv
        vol(i)%today = today
        read(input_unit,*,iostat=ios) vol(i)%expiry,vol(i)%delivery,vol(i)%volatility,vol(i)%scale
        if (ios /= 0) error stop 'invalid outright quote row'
    end do
    call read_spreads(today,training)
    call read_spreads(today,holdout)
    fit = fit_schwartz_smith(vol,training)
    print '(a,4(a,es24.16))', 'model', ',',fit%model%mean_reversion, ',',fit%model%short_volatility, &
        ',',fit%model%long_volatility, ',',fit%model%factor_correlation
    print '(a,i0,a,i0,a,l1,2(a,es24.16))', 'fit,',fit%status,',',fit%local_rank,',',fit%at_bound,',', &
        fit%rms,',',fit%max_residual
    do i = 1, size(holdout)
        prediction = ss_spread_price(fit%model,holdout(i))
        print '(a,i0,3(a,es24.16))', 'holdout,',i,',',holdout(i)%price,',',prediction,',',prediction-holdout(i)%price
    end do
    if (fit%status /= qf_ok) error stop 'calibration not converged'
contains
    subroutine read_spreads(today,quote)
        integer, intent(in) :: today
        type(ss_spread_quote), intent(out) :: quote(:)
        integer :: i, ios
        type(futures_spread_market) :: m

        do i = 1, size(quote)
            m%valuation_day = today
            read(input_unit,*,iostat=ios) m%option_expiry_day,m%first_maturity_day,m%second_maturity_day,m%margining, &
                m%first_price,m%second_price,m%expiry_discount,quote(i)%side,quote(i)%strike,quote(i)%price,quote(i)%scale
            if (ios /= 0) error stop 'invalid spread quote row'
            quote(i)%market = m
        end do
    end subroutine read_spreads
end program schwartz_smith_calibrate
