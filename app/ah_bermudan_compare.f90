program ah_bermudan_compare_cli
    use qf_equity, only: dp,qf_ok,status_name
    use qf_andreasen_huge, only: ah_slice
    use qf_ah_bermudan_compare, only: ah_bermudan_result,compare_ah_bermudan
    use qf_dupire, only: dupire_status_name
    implicit none
    type(ah_slice), allocatable :: slices(:)
    type(ah_bermudan_result) :: fit
    character(4096) :: path
    real(dp), allocatable :: dates(:),strikes(:)
    integer, allocatable :: side(:)
    real(dp) :: spot,floor,wing,pa,pe
    integer :: i,j,st,n,nq,nd,nodes,nx,nt,nk,u
    if (command_argument_count()/=1) error stop 'Usage: ah_bermudan_compare PANEL_FILE'
    call get_command_argument(1,path,status=st)
    if (st/=0) error stop 'Invalid file path'
    open(newunit=u,file=trim(path),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open panel'
    read(u,*,iostat=st) n,nq,nd,spot,floor,wing,nodes,nx,nt
    if (st/=0) error stop 'Expected N_EXPIRIES N_CONTRACTS N_DECISIONS SPOT FLOOR WING AH_NODES FD_X FD_T'
    if (n<2.or.n>16.or.nq<1.or.nq>256.or.nd<0.or.nd>4096) error stop 'Invalid dimensions'
    allocate(slices(n),strikes(nq),side(nq),dates(nd))
    do i=1,n
        read(u,*,iostat=st) slices(i)%time,slices(i)%forward,slices(i)%discount,nk
        if (st/=0) error stop 'Expected YEARS FORWARD DISCOUNT STRIKE_COUNT'
        if (nk<1.or.nk>64) error stop 'Invalid strike count'
        allocate(slices(i)%strikes(nk),slices(i)%calls(nk))
        do j=1,nk
            read(u,*,iostat=st) slices(i)%strikes(j),slices(i)%calls(j)
            if (st/=0) error stop 'Expected STRIKE CALL'
        end do
    end do
    do i=1,nq
        read(u,*,iostat=st) side(i),strikes(i)
        if (st/=0) error stop 'Expected SIDE STRIKE'
    end do
    do i=1,nd
        read(u,*,iostat=st) dates(i)
        if (st/=0) error stop 'Expected EXERCISE_TIME'
    end do
    close(u)
    fit=compare_ah_bermudan(slices,spot,side,strikes,dates,floor,wing,nx,nt,nodes)
    if (fit%status/=qf_ok) then
        print '(6a)', 'AH surface: ',status_name(fit%ah_surface_status),'; eSSVI surface: ', &
            dupire_status_name(fit%essvi_surface_status),'; benchmark: ',status_name(fit%status)
        stop 2
    end if
    print '(a,es22.14e3,a,es22.14e3)', '# AH fit RMS=',fit%ah_fit_rms,'; eSSVI fit RMS=',fit%essvi_fit_rms
    print '(a)', 'side,strike,ah_anchor,essvi_anchor,ah_euro,essvi_euro,ah_berm,essvi_berm,'// &
        'ah_premium,essvi_premium,premium_gap'
    do i=1,nq
        pa=fit%ah_berm(i)%price-fit%ah_euro(i)%price
        pe=fit%essvi_berm(i)%price-fit%essvi_euro(i)%price
        print '(i0,10(a,es23.15e3))',side(i),',',strikes(i),',',fit%ah_anchor(i),',',fit%essvi_anchor(i),',', &
            fit%ah_euro(i)%price,',',fit%essvi_euro(i)%price,',',fit%ah_berm(i)%price,',',fit%essvi_berm(i)%price, &
            ',',pa,',',pe,',',pa-pe
    end do
end program
