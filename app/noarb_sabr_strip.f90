program noarb_sabr_strip
    use, intrinsic :: iso_fortran_env, only: input_unit
    use qf_equity, only: dp,qf_ok
    use qf_sabr, only: sabr_parameters
    use qf_noarb_sabr, only: noarb_sabr_table,noarb_sabr_smile,noarb_sabr_info,noarb_sabr_quote, &
        load_noarb_sabr_table,make_noarb_sabr_smile,noarb_sabr_diagnostics,noarb_sabr_price
    implicit none
    type(noarb_sabr_table) :: table
    type(noarb_sabr_smile) :: smile
    type(noarb_sabr_info) :: info
    type(noarb_sabr_quote) :: quote
    type(sabr_parameters) :: p
    character(1024) :: path
    real(dp) :: f,t,discount,k
    integer :: n,i,side,ios,st
    path='data/noarb_sabr_absorption.txt'
    if (command_argument_count()>1) error stop 'usage: noarb_sabr_strip [absorption-table path]'
    if (command_argument_count()==1) call get_command_argument(1,path)
    call load_noarb_sabr_table(trim(path),table,st)
    if (st/=qf_ok) error stop 'could not read the pinned SABR absorption table'
    read(input_unit,*,iostat=ios) f,t,discount,p,n
    if (ios/=0) error stop 'expected forward T discount alpha beta nu rho count'
    if (n<1.or.n>100000) error stop 'invalid count'
    smile=make_noarb_sabr_smile(table,f,t,p)
    info=noarb_sabr_diagnostics(smile)
    print '(a,i0,5(a,es25.16e3))','# status=',info%status,',absorption=',info%absorption, &
        ',internal_forward=',info%internal_forward,',numerical_forward=',info%numerical_forward, &
        ',lower_support_ratio=',info%lower_support,',upper_support_ratio=',info%upper_support
    if (info%status/=qf_ok) stop 2
    print '(a)','side,strike,price,digital,density,implied_vol,status,iv_status'
    do i=1,n
        read(input_unit,*,iostat=ios) side,k
        if (ios/=0) error stop 'expected side (+1 call, -1 put) and strike'
        quote=noarb_sabr_price(smile,side,k,discount)
        print '(i0,a,5(es25.16e3,a),i0,a,i0)',side,',',k,',',quote%price,',',quote%digital,',', &
            quote%density,',',quote%implied_vol,',',quote%status,',',quote%iv_status
    end do
end program
