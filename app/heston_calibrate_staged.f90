program heston_calibrate_staged
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_is_finite
    use qf_equity, only: dp,qf_ok
    use qf_heston, only: heston_parameters,heston_result,heston_price_strip
    use qf_heston_calibration, only: heston_price_slice,heston_staged_fit,fit_heston_prices_staged
    implicit none
    type(heston_price_slice), allocatable :: slices(:)
    type(heston_parameters) :: lo,hi
    type(heston_parameters), allocatable :: starts(:)
    type(heston_staged_fit) :: staged
    character(12), parameter :: method(0:2)=[character(12)::'cos','mixed','short']
    character(1024) :: file
    integer :: unit,ntrain,nhold,nstart,i,j,n,rc,ncheck,mode,rep,repeats
    real(dp) :: maxerr,hold_rmse,t0,t1,train_rmse,train_max

    if (command_argument_count()<1.or.command_argument_count()>2) &
        error stop 'Usage: heston_calibrate_staged PANEL_FILE [REPEATS]'
    repeats=1
    if (command_argument_count()==2) then
        call get_command_argument(2,file,status=rc)
        if (rc/=0) error stop 'Invalid repetition count'
        read(file,*,iostat=rc) repeats
        if (rc/=0.or.repeats<1.or.repeats>100) error stop 'Invalid repetition count'
    end if
    call get_command_argument(1,file,status=rc)
    if (rc /= 0) error stop 'Invalid panel filename'
    open(newunit=unit,file=trim(file),status='old',action='read',iostat=rc)
    if (rc /= 0) error stop 'Could not open calibration panel'
    read(unit,*,iostat=rc) ntrain,nhold,nstart
    if (rc /= 0) error stop 'Invalid panel header'
    if (ntrain < 1 .or. ntrain > 500 .or. nhold < 0 .or. nhold > 500 .or. nstart < 1 .or. nstart > 20) &
        error stop 'Invalid slice or starting-point count'
    allocate(starts(nstart),slices(ntrain+nhold))
    call read_params(unit,lo)
    call read_params(unit,hi)
    do i=1,nstart
        call read_params(unit,starts(i))
    end do
    do i=1,ntrain+nhold
        associate(s=>slices(i))
            read(unit,*,iostat=rc) n,s%spot,s%maturity,s%rate,s%dividend_yield
            if (rc /= 0) error stop 'Invalid slice header'
            if (n < 1 .or. n > 10000) error stop 'Invalid strip size'
            allocate(s%side(n),s%strike(n),s%price(n),s%weight(n))
            do j=1,n
                read(unit,*,iostat=rc) s%side(j),s%strike(j),s%price(j),s%weight(j)
                if (rc /= 0) error stop 'Invalid strike row'
            end do
        end associate
    end do
    close(unit)
    print '(a)', 'start,method,status,rank,iterations,warm_iterations,warm_rows,warm_used,cold_retry,'// &
        'warm_cos_strips,warm_lpp3_strips,warm_fallbacks,final_cos_strips,cpusec,cos_train_norm_rmse,'// &
        'fourier_train_rmse,fourier_heldout_rmse,fourier_heldout_max,heldout_count,v0,kappa,theta,sigma,rho,'// &
        'warm_exact_evaluations,final_exact_evaluations'
    do i=1,nstart
        do mode=0,2
            call cpu_time(t0)
            do rep=1,repeats
                staged=fit_heston_prices_staged(slices(:ntrain),starts(i),lo,hi,mode)
            end do
            call cpu_time(t1)
            associate(fit=>staged%fit,w=>staged%warm_work,f=>staged%final_work)
                call heldout(slices(:ntrain),fit%model,train_max,train_rmse,ncheck)
                call heldout(slices(ntrain+1:),fit%model,maxerr,hold_rmse,ncheck)
                print '(i0,a,a,11(a,i0),5(a,es24.16e3),a,i0,5(a,es24.16e3),2(a,i0))', &
                    i,',',trim(method(mode)),',',fit%status,',',fit%rank,',',fit%iterations,',',staged%warm_iterations, &
                    ',',staged%warm_rows,',',merge(1,0,staged%used_warm),',',merge(1,0,staged%retried_cold), &
                    ',',w%cos_strips,',',w%lpp3_strips,',',w%fallback_strips,',',f%cos_strips, &
                    ',',(t1-t0)/repeats,',',fit%rmse,',',train_rmse,',',hold_rmse,',',maxerr,',',ncheck, &
                    ',',fit%model%v0,',',fit%model%kappa,',',fit%model%theta,',',fit%model%sigma,',',fit%model%rho, &
                    ',',w%exact_evaluations,',',f%exact_evaluations
            end associate
        end do
    end do
contains
    subroutine read_params(unit,p)
        integer, intent(in) :: unit
        type(heston_parameters), intent(out) :: p
        integer :: rc
        read(unit,*,iostat=rc) p%v0,p%kappa,p%theta,p%sigma,p%rho
        if (rc /= 0) error stop 'Invalid model parameter row'
    end subroutine read_params

    pure subroutine heldout(data,p,worst,rmse,count)
        type(heston_price_slice), intent(in) :: data(:)
        type(heston_parameters), intent(in) :: p
        real(dp), intent(out) :: worst,rmse
        integer, intent(out) :: count
        type(heston_result), allocatable :: values(:)
        real(dp) :: d,total
        integer :: i,j,nf,expected
        integer(int64) :: ne
        worst = 0
        total = 0
        count = 0
        expected = 0
        do i=1,size(data)
            associate(s=>data(i))
                expected = expected+size(s%strike)
                allocate(values(size(s%strike)))
                call heston_price_strip(s%side,s%spot,s%strike,s%maturity,s%rate,s%dividend_yield,p,values,ne,nf)
                do j=1,size(s%strike)
                    if (values(j)%status /= qf_ok) cycle
                    if (.not. ieee_is_finite(s%price(j))) cycle
                    if (s%price(j) < 0 .or. s%price(j) > 1.0e100_dp) cycle
                    d = abs(values(j)%price-s%price(j))
                    worst = max(worst,d)
                    total = total+d*d
                    count = count+1
                end do
                deallocate(values)
            end associate
        end do
        if (count == expected .and. count > 0) then
            rmse = sqrt(total/count)
        else
            rmse = ieee_value(0.0_dp,ieee_quiet_nan)
            worst = rmse
        end if
    end subroutine heldout
end program heston_calibrate_staged
