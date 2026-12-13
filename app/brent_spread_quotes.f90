program brent_spread_quotes
    use iso_fortran_env, only: iostat_end
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid,status_name
    use qf_dates, only: iso_day
    use qf_chain_text, only: read_record,split_fields,parse_real
    use qf_brent_spread, only: brm_market,brm_market_from_dates,brm_barrels
    use qf_bachelier, only: normal_result,normal_band_fit,normal_iv_band,normal_price,fit_normal_quote_strip
    use qf_brm_replay, only: brm_holdout_row,brm_holdout_result,replay_brm_strikes
    implicit none
    integer, parameter :: max_rows=4096
    real(dp) :: strike(max_rows),bid(max_rows),ask(max_rows),nprice,xprice,rate,df,nan
    integer :: sides(max_rows),u,st,n,j,ntrain
    character(4097) :: row,path
    character(64) :: option
    character(256) :: meta(9),cell(4)
    logical :: ok
    type(brm_market) :: m
    type(normal_band_fit) :: fit
    type(normal_iv_band) :: bands(max_rows)
    type(normal_result) :: g
    type(brm_holdout_result) :: replay
    type(brm_holdout_row) :: pred(max_rows)
    nan=ieee_value(0._dp,ieee_quiet_nan)
    if (command_argument_count()<1 .or. command_argument_count()>2) &
        error stop 'usage: brent_spread_quotes PANEL.csv [--train-strikes=N]'
    ntrain=0
    if (command_argument_count()==2) then
        call get_command_argument(2,option,status=st)
        if (st/=0 .or. option(:16)/='--train-strikes=') error stop 'expected --train-strikes=N'
        if (len_trim(option)<=16 .or. verify(trim(option(17:)),'0123456789')/=0) error stop 'invalid strike count'
        read(option(17:),*,iostat=st) ntrain
        if (st/=0 .or. ntrain<1 .or. ntrain>=max_rows) error stop 'invalid strike count'
    end if
    call get_command_argument(1,path,status=st)
    if (st/=0) error stop 'cannot read input path'
    open(newunit=u,file=trim(path),status='old',action='read',iostat=st)
    if (st/=0) error stop 'cannot open input panel'
    call read_record(u,row,st)
    if (st/=0) error stop 'missing market header'
    if (row(:3)==achar(239)//achar(187)//achar(191)) row=row(4:)
    if (row/='asof,fixing,premium,payment,near_month,next_month,near_price,next_price,rate') &
        error stop 'invalid market header'
    call read_record(u,row,st)
    if (st/=0) error stop 'missing market record'
    call split_fields(trim(row),meta,ok)
    if (.not. ok) error stop 'invalid market record'
    call parse_real(meta(7),nprice,ok)
    if (.not. ok) error stop 'invalid near price'
    call parse_real(meta(8),xprice,ok)
    if (.not. ok) error stop 'invalid next price'
    call parse_real(meta(9),rate,ok)
    if (.not. ok) error stop 'invalid rate'
    m=brm_market_from_dates(iso_day(meta(1)),iso_day(meta(2)),iso_day(meta(3)),iso_day(meta(4)), &
        meta(5),meta(6),nprice,xprice,rate)
    if (m%status/=qf_ok) error stop 'invalid BRM dates or market'
    call read_record(u,row,st)
    if (st/=0) error stop 'missing quote header'
    if (row/='side,strike,bid,ask') error stop 'expected side,strike,bid,ask'
    n=0
    do
        call read_record(u,row,st)
        if (st==iostat_end) exit
        if (st/=0) error stop 'unreadable quote row'
        if (len_trim(row)==0) cycle
        if (n==max_rows) error stop 'too many quotes'
        n=n+1
        call split_fields(trim(row),cell,ok)
        if (.not. ok) error stop 'bad quote CSV'
        select case(cell(1))
        case('C','c')
            sides(n)=qf_call
        case('P','p')
            sides(n)=qf_put
        case default
            error stop 'side must be C or P'
        end select
        call parse_real(cell(2),strike(n),ok)
        if (.not. ok) error stop 'invalid strike'
        call parse_real(cell(3),bid(n),ok)
        if (.not. ok) error stop 'invalid bid'
        call parse_real(cell(4),ask(n),ok)
        if (.not. ok) error stop 'invalid ask'
    end do
    close(u)
    if (n==0) error stop 'no quotes'
    df=m%quote_df
    if (ntrain>0) then
        call replay_brm_strikes(sides(:n),m%spread,strike(:n),m%t,df,bid(:n),ask(:n),ntrain,replay,pred(:n))
        write(*,'(a)') 'spread,fit_status,train_strikes,train_contracts,test_strikes,test_contracts,'// &
            'mid_inside,any_training_vol_inside,all_training_vols_inside,mean_miss,max_miss,'// &
            'train_vol_lo,train_vol_hi,train_vol,train_widen'
        write(*,'(g0,",",a,",",7(i0,","),5(g0,","),g0)') m%spread,status_name(replay%status), &
            replay%training_strikes,replay%training_contracts,replay%test_strikes,replay%test_contracts, &
            replay%inside,replay%possible,replay%universal,replay%mean_miss,replay%max_miss, &
            replay%fit%lo,replay%fit%hi,replay%fit%vol,replay%fit%widening
        write(*,'(a)') 'side,strike,bid,ask,fold,model_mid,model_lo,model_hi,distance,coverage,envelope'
        do j=1,n
            option='invalid'
            if (pred(j)%eligible) option='test'
            if (pred(j)%training) option='train'
            write(*,'(a,",",3(g0,","),a,",",4(g0,","),i0,",",i0)') &
                merge('C','P',sides(j)==qf_call),strike(j),bid(j),ask(j),trim(option),pred(j)%price, &
                pred(j)%model_lo,pred(j)%model_hi,pred(j)%distance,pred(j)%coverage,pred(j)%envelope
        end do
        stop
    end if
    call fit_normal_quote_strip(sides(:n),m%spread,strike(:n),m%t,df,bid(:n),ask(:n),fit,bands(:n))
    write(*,'(a)') 'spread,t_fix,premium_df,payment_df,quote_df,fit_status,valid_rows,total_rows,vol_lo,vol_hi,'// &
        'vol_at_fit,widen_each_side,usd_per_contract_widen'
    write(*,'(5(g0,","),a,",",2(i0,","),4(g0,","),g0)') m%spread,m%t,m%premium_df,m%payment_df,df, &
        status_name(fit%status),fit%valid_rows,n,fit%lo,fit%hi,fit%vol,fit%widening,brm_barrels*fit%widening
    write(*,'(a)') 'side,strike,bid,ask,row_status,vol_lo,vol_hi,fit_premium,fit_pv_contract,delta_near,delta_next'
    do j=1,n
        g=normal_result(nan,nan,nan,nan,qf_invalid)
        if (bands(j)%status/=qf_invalid) then
            if (ieee_is_finite(fit%vol)) g=normal_price(sides(j),m%spread,strike(j),m%t,df,fit%vol)
            if (m%t==0) g=normal_price(sides(j),m%spread,strike(j),m%t,df,0._dp)
        end if
        write(*,'(a,",",3(g0,","),a,",",5(g0,","),g0)') merge('C','P',sides(j)==qf_call),strike(j),bid(j),ask(j), &
            status_name(bands(j)%status),bands(j)%lo,bands(j)%hi,g%price,brm_barrels*g%price*m%premium_df, &
            g%delta*m%premium_df,-g%delta*m%premium_df
    end do
end program
