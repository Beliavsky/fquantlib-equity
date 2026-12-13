program american_approx_benchmark
    use iso_fortran_env, only: iostat_end
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_baw, only: baw_price,baw_result
    use qf_bjerksund, only: bjerksund_price,bjerksund_result
    use qf_fd, only: finite_difference_price,fd_result
    implicit none
    integer, parameter :: cap=500, repeats=1000
    integer :: unit,rc,n,i,j,method,side(cap),boundary(cap),worst(2)
    real(dp) :: s(cap),k(cap),t(cap),r(cap),q(cap),v(cap),ref(cap,2),approx(cap,2),fd(cap)
    real(dp) :: fine,errors(cap,2),near_shift,begin,finish,checksum
    logical :: near(cap)
    type(baw_result) :: a
    type(bjerksund_result) :: b
    type(fd_result) :: f

    open(newunit=unit,file='fixtures/american_approx_quantlib_141.csv',status='old',action='read')
    read(unit,*)
    n = 0
    do
        i = n+1
        if (i > cap) error stop 'benchmark fixture is too large'
        read(unit,*,iostat=rc) side(i),s(i),k(i),t(i),r(i),q(i),v(i),ref(i,1),boundary(i),ref(i,2)
        if (rc == iostat_end) exit
        if (rc /= 0) error stop 'invalid benchmark fixture'
        n = i
    end do
    close(unit)
    if (n /= 272) error stop 'benchmark fixture incomplete'
    near(:n) = boundary(:n)==1
    near_shift = 0
    do i = 1,n
        a = baw_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i))
        b = bjerksund_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i))
        f = finite_difference_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i),1024,1536,concentrated=.true.)
        if (any([a%status,b%status,f%status] /= qf_ok)) error stop 'missing accuracy benchmark price'
        approx(i,:) = [a%price,b%price]
        fd(i) = f%price
        errors(i,:) = abs(approx(i,:)-fd(i))
    end do
    do method = 1,2
        worst(method) = maxloc(errors(:n,method),dim=1)
    end do
    print '(a,i0)', 'Contracts compared: ',n
    print '(a,2es15.6)', 'Maximum errors vs. matching QuantLib engines (BAW, BS): ', &
        maxval(abs(approx(:n,:)-ref(:n,:)),dim=1)
    print '(a)', 'group,count,BAW_RMSE,BS_RMSE,BAW_max,BS_max'
    call metrics('all',[(.true.,i=1,n)])
    call metrics('calls',side(:n)==qf_call)
    call metrics('puts',side(:n)==qf_put)

    do i = 1,n
        if (.not. near(i) .and. all(worst /= i)) cycle
        f = finite_difference_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i),2048,3072,concentrated=.true.)
        if (f%status /= qf_ok) error stop 'missing refined price'
        fine = f%price
        if (near(i)) then
            near_shift = max(near_shift,abs(fine-fd(i)))
            errors(i,:) = abs(approx(i,:)-fine)
        end if
        if (any(worst == i)) then
            print '(a,i0,a,i0,a,6(f11.6,1x))', 'Worst-case index ',i,' side ',side(i),': S K T r q vol ', &
                s(i),k(i),t(i),r(i),q(i),v(i)
            print '(a,3es15.6)', 'BAW error, BS error, FD refinement shift: ',abs(approx(i,:)-fine),abs(fine-fd(i))
        end if
    end do
    call metrics('near BAW exercise boundary (fine FD)',near(:n))
    print '(a,es15.6)', 'Max boundary FD refinement shift: ',near_shift

    checksum = 0
    do method = 1,2
        call cpu_time(begin)
        do j = 1,repeats
            do i = 1,n
                if (method == 1) then
                    a = baw_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i))
                    checksum = checksum+a%price
                else
                    b = bjerksund_price(side(i),s(i),k(i),t(i),r(i),q(i),v(i))
                    checksum = checksum+b%price
                end if
            end do
        end do
        call cpu_time(finish)
        print '(a,a,f12.4)', 'Mean CPU microseconds: ',trim(merge('BAW: ','BS:  ',method==1)), &
            (finish-begin)*1.e6_dp/(n*repeats)
    end do
    print '(a,es18.9)', 'Timing checksum: ',checksum
contains
    subroutine metrics(label,mask)
        character(*), intent(in) :: label
        logical, intent(in) :: mask(:)
        real(dp) :: v(4)
        integer :: count_rows
        count_rows = count(mask)
        if (count_rows<1) error stop 'empty benchmark cohort'
        v(1) = sqrt(sum(errors(:n,1)**2,mask=mask)/count_rows)
        v(2) = sqrt(sum(errors(:n,2)**2,mask=mask)/count_rows)
        v(3) = maxval(errors(:n,1),mask=mask)
        v(4) = maxval(errors(:n,2),mask=mask)
        print '(a,a,i0,4(a,es15.6))',label,',',count_rows,',',v(1),',',v(2),',',v(3),',',v(4)
    end subroutine metrics
end program american_approx_benchmark
