program ah_surface_cli
    use qf_equity, only: dp,qf_ok,status_name
    use qf_andreasen_huge, only: ah_slice,ah_fit,ah_price,fit_andreasen_huge,evaluate_andreasen_huge, &
        ah_max_expiries,ah_max_strikes,ah_interpolated_price,evaluate_ah_linear
    use qf_ssvi, only: essvi_fit_result,ssvi_price,essvi_node,ssvi_parameters,fit_essvi_prices, &
        evaluate_essvi,evaluate_ssvi,interpolate_essvi_node,ssvi_status_name
    implicit none
    type(ah_slice), allocatable :: slices(:)
    type(ah_fit) :: ah
    type(essvi_fit_result) :: essvi
    type(ah_price) :: value
    type(ah_interpolated_price) :: linear
    type(ssvi_price) :: ref
    type(essvi_node) :: node
    character(4096) :: name
    integer, allocatable :: counts(:)
    real(dp), allocatable :: logk(:),normalized(:),prepaid(:),queries(:,:)
    real(dp) :: t,f,d,k,w
    integer :: ne,nq,nodes,u,st,i,j,n,lo,hi
    if (command_argument_count()/=1) error stop 'Usage: ah_surface PANEL_FILE'
    call get_command_argument(1,name,status=st)
    if (st/=0) error stop 'Invalid panel filename'
    open(newunit=u,file=trim(name),status='old',action='read',iostat=st)
    if (st/=0) error stop 'Cannot open AH panel'
    read(u,*,iostat=st) ne,nq,nodes
    if (st/=0) error stop 'Expected EXPIRY_COUNT QUERY_COUNT GRID_NODES'
    if (ne<1.or.ne>ah_max_expiries.or.nq<1.or.nq>4096) error stop 'Invalid panel size'
    allocate(slices(ne),counts(ne),prepaid(ne),queries(4,nq))
    do i=1,ne
        read(u,*,iostat=st) slices(i)%time,slices(i)%forward,slices(i)%discount,n
        if (st/=0) error stop 'Expected YEARS FORWARD DISCOUNT STRIKE_COUNT'
        if (n<1.or.n>ah_max_strikes) error stop 'Invalid strike count'
        counts(i)=n
        allocate(slices(i)%strikes(n),slices(i)%calls(n))
        do j=1,n
            read(u,*,iostat=st) slices(i)%strikes(j),slices(i)%calls(j)
            if (st/=0) error stop 'Expected STRIKE CALL_PREMIUM'
        end do
    end do
    do i=1,nq
        read(u,*,iostat=st) queries(:,i)
        if (st/=0) error stop 'Expected YEARS FORWARD DISCOUNT STRIKE for query'
    end do
    close(u)
    ah=fit_andreasen_huge(slices,nodes)
    if (ah%status/=qf_ok) error stop 'Invalid AH calibration panel'
    do i=1,ne
        write(*,'(a,i0,a,es20.11e3,a,l1,a,l1)') '# AH slice ',i,', RMS=',ah%rms(i), &
            ', converged=',ah%converged(i),', at bound=',ah%at_bound(i)
    end do
    allocate(logk(sum(counts)),normalized(sum(counts)))
    j=0
    do i=1,ne
        n=counts(i)
        prepaid(i)=slices(i)%forward*slices(i)%discount
        logk(j+1:j+n)=log(slices(i)%strikes/slices(i)%forward)
        normalized(j+1:j+n)=slices(i)%calls/prepaid(i)
        j=j+n
    end do
    essvi=fit_essvi_prices(counts,logk,normalized,prepaid)
    print '(a)','query,ah_call,ah_put,ah_local_vol,essvi_call,essvi_put,ah_status,essvi_status,'// &
        'ah_linear_call,ah_linear_put,ah_linear_status'
    do i=1,nq
        t=queries(1,i)
        f=queries(2,i)
        d=queries(3,i)
        k=queries(4,i)
        value=evaluate_andreasen_huge(ah%surface,t,f,d,k)
        linear=evaluate_ah_linear(ah%surface,t,f,d,k)
        ref= evaluate_essvi(essvi,0,0._dp)
        if (value%status==qf_ok.and.t>=slices(1)%time.and.essvi%status==qf_ok) then
            hi=1
            do while(hi<ne)
                if (t<=slices(hi)%time) exit
                hi=hi+1
            end do
            if (t==slices(hi)%time) then
                ref=evaluate_essvi(essvi,hi,log(k/f))
            else if (hi>1) then
                lo=hi-1
                w=(t-slices(lo)%time)/(slices(hi)%time-slices(lo)%time)
                node=interpolate_essvi_node(essvi,lo,w)
                if (node%status==qf_ok) ref=evaluate_ssvi(ssvi_parameters(node%rho,essvi%eta,essvi%gamma),node%theta,log(k/f))
            end if
        end if
        if (ref%status==qf_ok) then
            ref%normalized_call=ref%normalized_call*(d*f)
            ref%normalized_put=ref%normalized_put*(d*f)
        end if
        print '(i0,5(a,es23.15e3),4a,2(a,es23.15e3),2a)',i,',',value%call,',',value%put,',',value%local_vol,',', &
            ref%normalized_call,',',ref%normalized_put,',',status_name(value%status),',',ssvi_status_name(ref%status), &
            ',',linear%call,',',linear%put,',',status_name(linear%status)
    end do
end program
