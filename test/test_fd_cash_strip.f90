program test_fd_cash_strip
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan,ieee_quiet_nan,ieee_value
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_fd, only: finite_difference_price,fd_result,cash_dividends,make_cash_dividends
    use qf_fd_strip, only: finite_difference_strip
    implicit none
    integer, parameter :: size_strip=12,nx=1024,nt=2048
    integer :: u,ios,n,i,m,tag,side(size_strip),status
    real(dp) :: s,t,r,q,vol,cash(2),dates(2),k(size_strip),ref(size_strip),worst(3),nan,rs(6),deep
    type(fd_result) :: a(size_strip),b(size_strip),eu(size_strip),one(1),scalar,mixed(4),long(69),empty(0)
    type(cash_dividends) :: div,bad

    open(newunit=u,file='fixtures/fd_cash_strips_quantlib_141.csv',status='old',action='read')
    read(u,*)
    worst=0
    do m=1,3
        do i=1,size_strip
            read(u,*,iostat=ios) tag,side(i),s,k(i),t,r,q,vol,n,dates(1),cash(1),dates(2),cash(2),ref(i)
            if (ios/=0 .or. tag/=m .or. n<1 .or. n>2) error stop 'bad cash-strip fixture'
        end do
        call make_cash_dividends(dates(:n),cash(:n),div,status)
        if (status/=qf_ok) error stop 'bad cash event'
        a=finite_difference_strip(side,s,k,t,r,q,vol,nx,nt,dividends=div)
        b=finite_difference_price(side,s,k,t,r,q,vol,nx,nt,dividends=div,concentrated=.true.)
        if (any(a%status/=qf_ok) .or. any(b%status/=qf_ok)) error stop 'cash strip solve failed'
        worst(1)=max(worst(1),maxval(abs(a%price-b%price)))
        worst(2)=max(worst(2),maxval(abs(a%price-ref)))
        if (any(a%price<max(0._dp,side*(s-k))-1.e-10_dp)) error stop 'lost early exercise floor'
        if (m==1) then
            eu=finite_difference_strip(side,s,k,t,r,q,vol,nx,nt,american=.false.,dividends=div)
            if (any(eu%status/=qf_ok)) error stop 'European strip unavailable'
            if (any(a%price<eu%price-1.e-10_dp)) error stop 'American-European ordering'
            deep=a(1)%price-eu(1)%price
            if (deep<1._dp) error stop 'pre-dividend exercise premium missing'
        end if
        one=finite_difference_strip(side(1:1),s,k(1:1),t,r,q,vol,384,576,dividends=div)
        scalar=finite_difference_price(side(1),s,k(1),t,r,q,vol,384,576,dividends=div,concentrated=.true.)
        if (one(1)%status/=qf_ok .or. scalar%status/=qf_ok) error stop 'single-strike strip unavailable'
        rs=[one(1)%price,one(1)%delta,one(1)%gamma,scalar%price,scalar%delta,scalar%gamma]
        worst(3)=max(worst(3),maxval(abs(rs(:3)-rs(4:))))
    end do
    read(u,*,iostat=ios)
    if (ios/=iostat_end) error stop 'extra cash reference rows'
    close(u)
    print '(a,3(1x,es13.5))','Cash strips: largest differences vs scalar, QuantLib, and single-strike price/Greeks:',worst
    print '(a,es13.5)','One-day pre-dividend deep call early-exercise premium (American minus European): ',deep
    if (worst(1)>5.e-4_dp .or. worst(2)>2.e-3_dp .or. worst(3)>1.e-9_dp) error stop 'cash-strip mismatch'

    nan=ieee_value(0._dp,ieee_quiet_nan)
    mixed=finite_difference_strip([qf_put,qf_call,0,qf_put],100._dp,[90._dp,nan,110._dp,90._dp], &
        t,r,q,vol,128,192,dividends=div)
    if (any(mixed%status/=[qf_ok,qf_invalid,qf_invalid,qf_ok])) error stop 'invalid row poisoned batch'
    if (mixed(1)%price/=mixed(4)%price) error stop 'identical contracts differ'
    long=finite_difference_strip([(qf_call,i=1,69)],100._dp,[(101._dp,i=1,69)],t,r,q,vol,128,192,dividends=div)
    if (any(long%status/=qf_ok) .or. any(long%price/=long(1)%price)) error stop 'tiled batch discontinuity'
    mixed=finite_difference_strip([qf_put,qf_call,qf_put,qf_call],100._dp,[90._dp,90._dp,110._dp,110._dp], &
        0._dp,r,q,vol,64,64)
    if (any(mixed%status/=qf_ok) .or. any(mixed%price/=[0._dp,10._dp,10._dp,0._dp])) error stop 'strip at expiry'
    if (.not. all(ieee_is_nan(mixed%gamma))) error stop 'expiry gamma should be unavailable'
    mixed=finite_difference_strip([qf_put],100._dp,[90._dp,90._dp,110._dp,110._dp],t,r,q,vol,64,64)
    if (any(mixed%status/=qf_invalid)) error stop 'shape mismatch'
    one=finite_difference_strip([qf_call],100._dp,[105._dp],t,r,q,vol,64,64,dividends=bad)
    if (one(1)%status/=qf_invalid) error stop 'invalid event schedule used'
    empty=finite_difference_strip([integer::],100._dp,[real(dp)::],t,r,q,vol,64,64)
end program test_fd_cash_strip
