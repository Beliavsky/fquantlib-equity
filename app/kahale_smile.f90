program kahale_smile_demo
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use iso_fortran_env, only: input_unit,iostat_end
    use qf_equity, only: dp,qf_put,qf_ok
    use qf_kahale, only: kahale_smile,kahale_quote,fit_kahale,kahale_price
    use qf_call_fit, only: call_fit_result,fit_call_prices
    implicit none
    type(kahale_smile) :: s
    type(kahale_quote) :: q
    type(call_fit_result) :: fit
    real(dp), allocatable :: k(:),bid(:),ask(:),mid(:)
    real(dp) :: f,h,t,df,x,p,nan
    integer :: n,nq,iexp,lf,rf,left,right,st,i,j,side,io,inside
    nan=ieee_value(0._dp,ieee_quiet_nan)
    do
        read(input_unit,*,iostat=io) f,h,t,df,n,nq,iexp,lf,rf
        if (io==iostat_end) exit
        if (io/=0) error stop 'expected F shift T discount anchors queries expwing first last'
        if (n<3.or.n>4096.or.nq<0.or.nq>10000.or.f+h<=0) error stop 'invalid header'
        allocate(k(n),bid(n),ask(n),mid(n))
        do i=1,n
            read(input_unit,*) k(i),bid(i),ask(i),mid(i)
        end do
        if (lf==0) lf=1
        if (rf==0) rf=n
        call fit_kahale(f,k,mid,s,left,right,st,h,iexp==1,lf,rf)
        fit=fit_call_prices((k+h)/(f+h),bid/(f+h),ask/(f+h),mid/(f+h))
        write(*,'(a,4(1x,i0),1x,es25.16e3)') 'FIT',st,left,right,fit%status,fit%relaxation*(f+h)
        do i=1,nq
            read(input_unit,*) side,x
            q=kahale_price(s,side,x,df,t)
            p=nan
            inside=0
            if (fit%status==qf_ok.and.x>=k(1).and.x<=k(n)) then
                inside=1
                j=1
                do while (j<n-1)
                    if (x<k(j+1)) exit
                    j=j+1
                end do
                p=(f+h)*(fit%price(j)+(x-k(j))/(k(j+1)-k(j))*(fit%price(j+1)-fit%price(j)))
                if (side==qf_put) p=p+x-f
                p=max(p,0._dp)*df
            end if
            write(*,'(a,1x,i0,3(1x,es25.16e3),2(1x,i0),1x,es25.16e3)') &
                'QUERY',q%status,q%price,q%digital,q%iv,q%iv_status,inside,p
        end do
        deallocate(k,bid,ask,mid)
    end do
end program kahale_smile_demo
