program choi_basket
    use iso_fortran_env, only: input_unit,output_unit
    use qf_equity, only: dp
    use qf_choi_basket, only: choi_basket_result,choi_basket_stats,choi_max_assets,european_choi_basket_strip
    implicit none
    type(choi_basket_result), allocatable :: row(:)
    type(choi_basket_stats) :: st
    real(dp) :: f(choi_max_assets),v(choi_max_assets),w(choi_max_assets),c(choi_max_assets,choi_max_assets),t,d,effort
    real(dp), allocatable :: strike(:)
    integer, allocatable :: side(:)
    integer :: cases,n,m,budget,control,i,j,io

    read(input_unit,*,iostat=io) cases
    if (io/=0) error stop 'expected case count'
    if (cases<1 .or. cases>10000) error stop 'invalid case count'
    write(output_unit,'(a)') 'case,leg,side,strike,status,price,raw,forward,quadrature_forward,' // &
        'effective_effort,nodes,sign_repair,order_reduced,exact'
    do i=1,cases
        read(input_unit,*,iostat=io) n,m,t,d,effort,budget,control
        if (io/=0) error stop 'expected assets, legs, maturity, df, effort, budget, control'
        if (n<1 .or. n>choi_max_assets .or. m<1 .or. m>4096) error stop 'invalid sizes'
        if (control/=0.and.control/=1) error stop 'control must be 0 or 1'
        allocate(side(m),strike(m),row(m))
        do j=1,n
            read(input_unit,*,iostat=io) f(j),v(j),w(j)
            if (io/=0) error stop 'expected forward, volatility, holding'
        end do
        do j=1,n
            read(input_unit,*,iostat=io) c(j,:n)
            if (io/=0) error stop 'expected correlation row'
        end do
        do j=1,m
            read(input_unit,*,iostat=io) side(j),strike(j)
            if (io/=0) error stop 'expected side, strike'
        end do
        call european_choi_basket_strip(f(:n),v(:n),w(:n),c(:n,:n),t,d,side,strike,effort,budget,control==1,row,st)
        do j=1,m
            write(output_unit,'(i0,2(",",i0),",",es24.16e3,",",i0,5(",",es24.16e3),",",i0,3(",",l1))') &
                i,j,side(j),strike(j),row(j)%status,row(j)%price,row(j)%raw_price,st%forward,st%quadrature_forward, &
                st%effective_effort,st%nodes,st%sign_repair,st%order_reduced,st%exact
        end do
        deallocate(side,strike,row)
    end do
end program choi_basket
