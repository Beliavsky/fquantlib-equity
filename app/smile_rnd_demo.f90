module smile_rnd_demo_data
    use qf_equity, only: dp,black_price
    use qf_kahale, only: kahale_smile,kahale_quote,kahale_price
    implicit none
    real(dp) :: fw,sd,skew,smile_curve
    integer :: mode
    type(kahale_smile) :: kfit
contains
    pure real(dp) function synthetic(side,k) result(p)
        integer, intent(in) :: side
        real(dp), intent(in) :: k
        real(dp) :: y
        y=log(k/fw)
        p=black_price(side,fw,k,1._dp,sd*sqrt(.5_dp*(1+skew*smile_curve*y+ &
                                         sqrt((smile_curve*y+skew)**2+1-skew*skew))))
    end function synthetic
    pure real(dp) function premium(side,k) result(p)
        integer, intent(in) :: side
        real(dp), intent(in) :: k
        type(kahale_quote) :: v
        if (mode==0) then
            p=synthetic(side,k)
        else
            v=kahale_price(kfit,side,k,1._dp,0._dp)
            p=v%price
        end if
    end function premium
end module smile_rnd_demo_data

program smile_rnd_demo
    use iso_fortran_env, only: input_unit,iostat_end
    use qf_equity, only: dp,qf_ok,qf_call
    use qf_kahale, only: fit_kahale
    use qf_smile_rnd
    use smile_rnd_demo_data
    implicit none
    type(smile_rnd) :: model
    type(rnd_probability) :: prob
    type(rnd_result) :: rr,dd
    real(dp), allocatable :: strikes(:),calls(:)
    real(dp) :: lo,hi,nstd,a,b,c,d,x
    integer :: n,i,side,st,nt,nk,nq,io,l,r
    do
        read(input_unit,*,iostat=io) mode,fw,sd,skew,smile_curve,lo,hi,n,nstd,nt,nk,nq
        if (io==iostat_end) exit
        if (io/=0) error stop 'expected mode F stddev skew phi lo hi nodes n_std anchors strikes quantiles'
        if (nt<0.or.nt>4096.or.nk<0.or.nk>10000.or.nq<0.or.nq>10000.or.mode<0.or.mode>2) error stop 'invalid counts'
        if (mode/=0) then
            allocate(strikes(nt),calls(nt))
            read(input_unit,*) strikes
            do i=1,nt
                calls(i)=synthetic(qf_call,strikes(i))
            end do
            call fit_kahale(fw,strikes,calls,kfit,l,r,st,exponential=mode==2)
            if (st/=qf_ok) error stop 'Kahale anchors are not fit'
            deallocate(strikes,calls)
        end if
        call fit_smile_rnd(premium,fw,sd,lo,hi,model,st,n,nstd)
        call smile_rnd_range(model,a,b,c,d,i)
        write(*,'(a,1x,i0,4(1x,es25.16e3))') 'FIT',st,a,b,c,d
        do i=1,nk
            read(input_unit,*) x
            prob=smile_rnd_probability(premium,fw,x)
            dd=smile_rnd_density(premium,x)
            write(*,'(a,1x,i0,2(1x,es25.16e3),1x,i0,1x,es25.16e3)') 'LAW',prob%status,prob%cdf,prob%survival,dd%status,dd%value
        end do
        do i=1,nq
            read(input_unit,*) side,x
            rr=smile_rnd_tail_quantile(model,x,side)
            write(*,'(a,1x,i0,1x,es25.16e3)') 'QUANTILE',rr%status,rr%value
        end do
    end do
end program smile_rnd_demo
