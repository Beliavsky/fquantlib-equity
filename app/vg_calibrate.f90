program vg_calibrate
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_ill_conditioned,black_price
    use qf_variance_gamma, only: vg_parameters,vg_result,variance_gamma_discount_strip
    use qf_vg_calibration, only: vg_price_slice,vg_fit_result,fit_vg_prices
    implicit none
    type(vg_price_slice), allocatable :: data(:)
    type(vg_parameters), allocatable :: starts(:)
    type(vg_parameters) :: lo,hi
    type(vg_fit_result) :: fit
    character(4096) :: path
    integer :: unit,nt,nh,ns,i,j,n,st,usable
    real(dp) :: hold_rmse,hold_max,vol,black_hold_rmse,black_hold_max
    logical :: baseline_ok

    if (command_argument_count()/=1) error stop 'Usage: vg_calibrate PANEL_FILE'
    call get_command_argument(1,path,status=st)
    if (st/=0) error stop 'Invalid panel filename'
    open(newunit=unit,file=trim(path),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open VG calibration panel'
    read(unit,*,iostat=st) nt,nh,ns
    if (st/=0) error stop 'Invalid panel header'
    if (nt<1 .or. nt+int(nh,int64)>512 .or. nh<0 .or. ns<1 .or. ns>20) error stop 'Invalid panel counts'
    allocate(starts(ns),data(nt+nh))
    call get_parameters(unit,lo)
    call get_parameters(unit,hi)
    do i=1,ns
        call get_parameters(unit,starts(i))
    end do
    do i=1,nt+nh
        associate(s=>data(i))
            read(unit,*,iostat=st) n,s%spot,s%maturity,s%rate_df,s%yield_df
            if (st/=0) error stop 'Invalid slice header'
            if (n<1 .or. n>4096) error stop 'Invalid slice size'
            allocate(s%side(n),s%strike(n),s%price(n),s%weight(n))
            do j=1,n
                read(unit,*,iostat=st) s%side(j),s%strike(j),s%price(j),s%weight(j)
                if (st/=0) error stop 'Invalid quote row'
            end do
        end associate
    end do
    close(unit)
    if (.not. all(ieee_is_finite(data%maturity))) error stop "Nonfinite maturity"
    if (any(data%maturity<=0) .or. any(data%maturity>30)) error stop "Maturity outside (0,30]"
    do i=nt+1,nt+nh
        if (any(abs(data(:nt)%maturity-data(i)%maturity)<=1.e-12_dp)) &
            error stop 'A holdout expiry also appears in training'
    end do

    print '(a)', 'start,status,rank,atm_only,at_bound,iterations,price_calls,sigma,nu,theta,train_normalized_rmse,'// &
        'train_price_rmse,holdout_price_rmse,holdout_max_error,black_sigma,black_holdout_rmse,black_holdout_max_error'
    usable=0
    baseline_ok=.false.
    do i=1,ns
        fit=fit_vg_prices(data(:nt),starts(i),lo,hi)
        if (fit%status==qf_ok .or. fit%status==qf_ill_conditioned) usable=usable+1
        if (.not. baseline_ok .and. ieee_is_finite(fit%price_rmse)) then
            vol=fit_black(data(:nt))
            call errors(data(nt+1:),fit%model,black_hold_rmse,black_hold_max,vol)
            baseline_ok=.true.
        end if
        call errors(data(nt+1:),fit%model,hold_rmse,hold_max)
        if (.not. baseline_ok) then
            vol=ieee_value(0._dp,ieee_quiet_nan)
            black_hold_rmse=vol
            black_hold_max=vol
        end if
        print '(i0,6(a,i0),10(a,es24.16e3))',i,',',fit%status,',',fit%rank,',',merge(1,0,fit%atm_only), &
            ',',merge(1,0,fit%at_bound),',',fit%iterations,',',fit%pricing_calls, &
            ',',fit%model%sigma,',',fit%model%nu,',',fit%model%theta,',',fit%normalized_rmse, &
            ',',fit%price_rmse,',',hold_rmse,',',hold_max,',',vol,',',black_hold_rmse,',',black_hold_max
    end do
    if (usable==0) stop 2
contains
    subroutine get_parameters(unit,p)
        integer, intent(in) :: unit
        type(vg_parameters), intent(out) :: p
        integer :: st
        read(unit,*,iostat=st) p%sigma,p%nu,p%theta
        if (st/=0) error stop 'Invalid VG parameter row (expected sigma nu theta)'
    end subroutine get_parameters

    pure subroutine errors(data,p,rmse,largest,black)
        type(vg_price_slice), intent(in) :: data(:)
        type(vg_parameters), intent(in) :: p
        real(dp), intent(out) :: rmse,largest
        real(dp), optional, intent(in) :: black
        type(vg_result), allocatable :: prices(:)
        real(dp), allocatable :: delta(:)
        real(dp) :: nan,sumsq,peak
        integer :: i,n
        nan=ieee_value(0._dp,ieee_quiet_nan)
        rmse=nan
        largest=nan
        n=0
        sumsq=0
        peak=0
        do i=1,size(data)
            associate(s=>data(i))
                if (.not. all(ieee_is_finite(s%price))) return
                if (any(s%price<0) .or. any(s%price>1.e45_dp)) return
                if (present(black)) then
                    if (.not. black_market(s)) return
                    delta=black_price(s%side,s%spot*s%yield_df/s%rate_df,s%strike,s%rate_df,black*sqrt(s%maturity))-s%price
                    if (.not. all(ieee_is_finite(delta))) return
                else
                    prices=variance_gamma_discount_strip(s%side,s%spot,s%strike,s%maturity,s%rate_df,s%yield_df,p)
                    if (any(prices%status/=qf_ok)) return
                    delta=prices%price-s%price
                end if
                sumsq=sumsq+sum(delta**2)
                peak=max(peak,maxval(abs(delta)))
                n=n+size(delta)
            end associate
        end do
        if (n==0) return
        rmse=sqrt(sumsq/n)
        largest=peak
    end subroutine errors

    pure logical function black_market(s) result(ok)
        type(vg_price_slice), intent(in) :: s
        ok=.false.
        if (.not. all(ieee_is_finite([s%spot,s%rate_df,s%yield_df,s%maturity]))) return
        if (s%spot<=0 .or. s%spot>1.e30_dp .or. min(s%rate_df,s%yield_df)<1.e-30_dp) return
        if (max(s%rate_df,s%yield_df)>1.e30_dp .or. s%maturity<=0 .or. s%maturity>30) return
        ok=.true.
    end function black_market

    pure real(dp) function fit_black(data) result(vol)
        type(vg_price_slice), intent(in) :: data(:)
        integer, parameter :: n=64
        real(dp), parameter :: g=(sqrt(5._dp)-1)/2
        real(dp) :: value(0:n),a,b,c,d,fc,fd,largest_weight
        integer :: j,m,i
        largest_weight=0
        do i=1,size(data)
            largest_weight=max(largest_weight,maxval(data(i)%weight))
        end do
        do j=0,n
            value(j)=black_loss(data,4._dp*j/n,largest_weight)
        end do
        m=minloc(value,dim=1)-1
        a=4._dp*max(0,m-1)/n
        b=4._dp*min(n,m+1)/n
        c=b-g*(b-a)
        d=a+g*(b-a)
        fc=black_loss(data,c,largest_weight)
        fd=black_loss(data,d,largest_weight)
        do j=1,45
            if (fc<=fd) then
                b=d
                d=c
                fd=fc
                c=b-g*(b-a)
                fc=black_loss(data,c,largest_weight)
            else
                a=c
                c=d
                fc=fd
                d=a+g*(b-a)
                fd=black_loss(data,d,largest_weight)
            end if
        end do
        vol=(a+b)/2
        if (value(m)<black_loss(data,vol,largest_weight)) vol=4._dp*m/n
    end function fit_black

    pure real(dp) function black_loss(data,vol,scale) result(loss)
        type(vg_price_slice), intent(in) :: data(:)
        real(dp), intent(in) :: vol,scale
        real(dp), allocatable :: delta(:)
        integer :: i
        loss=0
        do i=1,size(data)
            associate(s=>data(i))
                delta=black_price(s%side,s%spot*s%yield_df/s%rate_df,s%strike,s%rate_df,vol*sqrt(s%maturity))-s%price
                loss=loss+sum((delta/s%spot*(s%weight/scale))**2)
            end associate
        end do
    end function black_loss
end program vg_calibrate
