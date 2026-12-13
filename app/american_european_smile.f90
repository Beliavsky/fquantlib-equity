program american_european_smile
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use, intrinsic :: iso_fortran_env, only: input_unit
    use qf_equity, only: dp,qf_ok,qf_call,qf_put
    use qf_cash, only: cash_dividends,make_cash_dividends,max_cash_events
    use qf_fd, only: fd_max_space,fd_max_time
    use qf_chain_text, only: csv_real
    use qf_american_smile
    implicit none
    type(cash_dividends) :: schedule
    type(european_quote_band) :: c,p
    type(american_smile_node) :: row
    real(dp), allocatable :: cash_times(:),cash_amounts(:)
    real(dp) :: s,t,r,q,f,k,prev,df,bid_c,ask_c,bid_p,ask_p
    integer :: nx,nt,nd,n,i,m,ios
    character(12), parameter :: models(2)=[character(12)::'spot_jump','escrowed']
    read(input_unit,*,iostat=ios) s,t,r,q,f,nx,nt,nd,n
    if (ios/=0) error stop 'expected s t r q forward nx nt number_of_dividends number_of_strikes'
    if (.not.all(ieee_is_finite([s,t,r,q,f]))) error stop 'nonfinite market'
    if (min(s,t,f)<=0) error stop 'market inputs must be positive'
    if (abs(r*t)>100) error stop "invalid discount exponent"
    df=exp(-r*t)
    if (nd<0.or.nd>max_cash_events.or.n<1.or.n>4096) error stop 'invalid counts'
    if (nx<16.or.nx>fd_max_space.or.mod(nx,2)/=0.or.nt<1.or.nt>fd_max_time) error stop 'invalid grid'
    allocate(cash_times(nd),cash_amounts(nd))
    do i=1,nd
        read(input_unit,*,iostat=ios) cash_times(i),cash_amounts(i)
        if (ios/=0) error stop 'expected dividend time and cash amount'
    end do
    if (any(cash_times>=t)) error stop 'cash dividends must precede expiry'
    call make_cash_dividends(cash_times,cash_amounts,schedule,ios)
    if (ios/=qf_ok) error stop 'invalid cash schedule'
    print '(a)', 'model,strike,pair_status,gap,intersection_bid,intersection_ask,node_iv,'// &
        'parity_forward_low,parity_forward_high,'// &
        'call_status,call_book,call_bid_status,call_ask_status,call_eur_bid_status,call_eur_ask_status,'// &
        'call_black_bid_status,call_black_ask_status,call_model_bid_iv,call_model_ask_iv,'// &
        'call_eur_bid,call_eur_ask,call_black_bid_iv,call_black_ask_iv,'// &
        'put_status,put_book,put_bid_status,put_ask_status,put_eur_bid_status,put_eur_ask_status,'// &
        'put_black_bid_status,put_black_ask_status,put_model_bid_iv,put_model_ask_iv,'// &
        'put_eur_bid,put_eur_ask,put_black_bid_iv,put_black_ask_iv'
    prev=0
    do i=1,n
        read(input_unit,*,iostat=ios) k,bid_c,ask_c,bid_p,ask_p
        if (ios/=0) error stop 'expected strike call bid/ask and put bid/ask'
        if (.not.ieee_is_finite(k)) error stop 'nonfinite strike'
        if (k<=prev) error stop 'strikes must be positive and strictly increasing'
        prev=k
        do m=1,2
            c=convert_american_band(qf_call,s,k,t,r,q,f,bid_c,ask_c,nx,nt,schedule,m==2)
            p=convert_american_band(qf_put,s,k,t,r,q,f,bid_p,ask_p,nx,nt,schedule,m==2)
            row=american_smile_pair(c,p,k,df)
            print '(a)', trim(models(m))//','//csv_real(k)//','//smile_pair_status_name(row%status)//','// &
                csv_real(row%gap)//','//csv_real(row%lower)//','//csv_real(row%upper)//','//csv_real(row%vol)//','// &
                csv_real(row%parity_low)//','//csv_real(row%parity_high)//','//band_csv(c)//','//band_csv(p)
        end do
    end do
contains
    pure function band_csv(b) result(str)
        type(european_quote_band), intent(in) :: b
        character(:), allocatable :: str
        character(96) :: prefix
        write(prefix,'(7(i0,a),i0)') b%status,',',b%book_status,',',b%american_status(1),',',b%american_status(2),',', &
            b%european_status(1),',',b%european_status(2),',',b%black_status(1),',',b%black_status(2)
        str=trim(prefix)//','//csv_real(b%model_iv(1))//','//csv_real(b%model_iv(2))//','// &
            csv_real(b%european(1))//','//csv_real(b%european(2))//','//csv_real(b%black_iv(1))//','//csv_real(b%black_iv(2))
    end function
end program
