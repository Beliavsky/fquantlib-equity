program baw_benchmark
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok
    use qf_baw, only: baw_price,baw_result
    use qf_fd, only: finite_difference_price,fd_result
    implicit none
    integer, parameter :: cap=500, repeats_baw=800, repeats_fd=2
    integer :: unit,rc,n,i,j,side(cap),boundary(cap),n_boundary,iw
    real(dp) :: s(cap),k(cap),t(cap),r(cap),q(cap),v(cap),ref(cap),baw(cap),difference(cap)
    real(dp) :: a0,a1,f0,f1,btime,ftime,checksum,near_error,near_gap,ref_error
    type(baw_result) :: a
    type(fd_result) :: f,g

    open(newunit=unit,file='fixtures/baw_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    n = 0
    do
        i = n+1
        if (i > cap) error stop 'benchmark fixture is too large'
        read(unit,*,iostat=rc) side(i),s(i),k(i),t(i),r(i),q(i),v(i),ref(i),boundary(i)
        if (rc == iostat_end) exit
        if (rc /= 0) error stop 'invalid benchmark fixture'
        n = i
    end do
    close(unit)
    n_boundary = count(boundary(:n)==1)
    if (n < 1 .or. n_boundary < 1) error stop 'benchmark fixture incomplete'

    ! Reference: finer concentrated PDE grids. BAW timing uses the same
    ! cases as the ordinary 320x480 FD timing, not the accuracy grid.
    near_error = 0
    near_gap = 0
    do i = 1,n
        a = baw_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i))
        f = finite_difference_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i),1024,1536,concentrated=.true.)
        if (a%status /= qf_ok .or. f%status /= qf_ok) error stop 'accuracy benchmark price missing'
        baw(i) = a%price
        difference(i) = a%price-f%price
        if (boundary(i) == 1) then
            g = finite_difference_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i),2048,3072,concentrated=.true.)
            if (g%status /= qf_ok) error stop 'boundary reference failed'
            near_error = max(near_error,abs(a%price-g%price))
            near_gap = max(near_gap,abs(f%price-g%price))
        end if
    end do
    iw = maxloc(abs(difference(:n)),dim=1)
    g = finite_difference_price(side(iw),s(iw),k(iw),t(iw),r(iw),q(iw),v(iw),2048,3072,concentrated=.true.)
    if (g%status /= qf_ok) error stop 'worst-case refinement failed'
    ref_error = abs(baw(iw)-g%price)
    print '(a,i0,a,i0)', 'Accuracy cases: ',n,'; near-boundary cases: ',n_boundary
    print '(a,es14.6)', 'Maximum difference vs. QuantLib 1.41: ',maxval(abs(baw(:n)-ref(:n)))
    print '(a,es14.6)', 'RMSE vs. 1024x1536 FD: ',sqrt(sum(difference(:n)**2)/n)
    print '(a,es14.6)', 'Maximum absolute difference vs. 1024x1536 FD: ',abs(difference(iw))
    print '(a,i0,a,6(f12.6,1x))', 'Worst-case side: ',side(iw),'; S K T r q vol: ',s(iw),k(iw),t(iw),r(iw),q(iw),v(iw)
    print '(a,2es14.6)', 'Worst-case difference vs. 2048x3072 FD, and FD refinement shift: ', &
        ref_error,abs(baw(iw)-g%price-difference(iw))
    print '(a,es14.6)', 'Near-boundary max difference vs. 2048x3072 FD: ',near_error
    print '(a,es14.6)', 'Near-boundary max FD refinement shift: ',near_gap

    checksum = 0
    call cpu_time(a0)
    do j = 1,repeats_baw
        do i = 1,n
            a = baw_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i))
            checksum = checksum+a%price
        end do
    end do
    call cpu_time(a1)
    call cpu_time(f0)
    do j = 1,repeats_fd
        do i = 1,n
            f = finite_difference_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i),320,480)
            if (f%status /= qf_ok) error stop 'timed FD price missing'
            checksum = checksum+f%price
        end do
    end do
    call cpu_time(f1)
    btime = 1.e6_dp*(a1-a0)/(repeats_baw*n)
    ftime = 1.e6_dp*(f1-f0)/(repeats_fd*n)
    print '(a,f12.3)', 'BAW mean CPU microseconds per price: ',btime
    print '(a,f12.3)', 'FD (320x480) mean CPU microseconds per call: ',ftime
    if (btime > 0) print '(a,f12.1)', 'FD/BAW CPU time ratio: ',ftime/btime
    print '(a,es18.9)', 'Timing checksum: ',checksum
end program baw_benchmark
