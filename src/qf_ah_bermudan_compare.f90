! Controlled comparison of native AH and eSSVI-fed local-volatility pricing.
! The FD solver, dates, transport, mesh, short-time floor and wings are common.
module qf_ah_bermudan_compare
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_no_convergence,qf_call,qf_put
    use qf_andreasen_huge, only: ah_slice,ah_fit,ah_price,fit_andreasen_huge,evaluate_andreasen_huge,ah_local_vol_row
    use qf_ssvi, only: essvi_fit_result,ssvi_price,fit_essvi_prices,evaluate_essvi,max_ssvi_expiries
    use qf_dupire, only: dupire_result,essvi_local_vol
    use qf_discount, only: forward_path
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    use qf_fd, only: fd_result
    use qf_local_vol_strip, only: local_vol_strip
    implicit none
    private
    integer, parameter :: nk=320,nt=120
    type, public :: ah_bermudan_result
        integer :: status=qf_invalid,ah_surface_status=qf_invalid,essvi_surface_status=qf_invalid
        real(dp) :: ah_fit_rms=0,essvi_fit_rms=0
        real(dp), allocatable :: ah_anchor(:),essvi_anchor(:)
        type(fd_result), allocatable :: ah_euro(:),ah_berm(:),essvi_euro(:),essvi_berm(:)
    end type
    public :: compare_ah_bermudan
contains
    pure function compare_ah_bermudan(slices,spot,side,strikes,decisions,short_floor,wing,space_steps,time_steps, &
        ah_nodes,mesh_vol) result(out)
        type(ah_slice), intent(in) :: slices(:)
        real(dp), intent(in) :: spot,strikes(:),decisions(:),short_floor,wing
        integer, intent(in) :: side(:),space_steps,time_steps
        integer, intent(in), optional :: ah_nodes
        real(dp), intent(in), optional :: mesh_vol
        type(ah_bermudan_result) :: out
        type(ah_fit) :: ah
        type(essvi_fit_result) :: ssvi
        type(ah_price) :: a
        type(ssvi_price) :: e
        type(dupire_result) :: d
        type(forward_path) :: rates,yields
        type(exercise_schedule) :: exercise
        real(dp), allocatable :: times(:),x(:),normalized(:),prepaid(:),ah_table(:,:),ssvi_table(:,:),lo(:),hi(:)
        integer, allocatable :: counts(:)
        real(dp) :: previous,previous_logf,previous_logd,dt,carry,query,t,vol,ks(0:nk),avs(0:nk),scale
        integer :: i,j,b,n,k,m,st,which,st_row(0:nk),col
        n=size(slices)
        m=size(strikes)
        if (n<2.or.n>max_ssvi_expiries.or.m<1.or.m>256.or.size(side)/=m) return
        if (.not.all(ieee_is_finite([spot,short_floor,wing,strikes,decisions]))) return
        if (min(spot,minval(strikes))<1.e-50_dp.or.max(spot,maxval(strikes))>1.e50_dp) return
        if (wing<=0.or.wing>2.or.short_floor<=0) return
        if (any(side/=qf_call.and.side/=qf_put)) return
        ah=fit_andreasen_huge(slices,ah_nodes)
        if (ah%status/=qf_ok) return
        times=slices%time
        t=times(n)
        if (short_floor>=times(1)) return
        if (any(decisions>=t)) return
        call make_exercise_schedule(decisions,exercise,st)
        if (st/=qf_ok) return
        allocate(counts(n),prepaid(n),lo(n),hi(n))
        lo=-wing
        hi=wing
        counts=[(size(slices(i)%strikes),i=1,n)]
        allocate(x(sum(counts)),normalized(sum(counts)))
        k=0
        do i=1,n
            prepaid(i)=slices(i)%forward*slices(i)%discount
            x(k+1:k+counts(i))=log(slices(i)%strikes/slices(i)%forward)
            normalized(k+1:k+counts(i))=slices(i)%calls/prepaid(i)
            k=k+counts(i)
        end do
        ssvi=fit_essvi_prices(counts,x,normalized,prepaid)
        out%essvi_surface_status=ssvi%status
        if (ssvi%status/=qf_ok) then
            out%status=ssvi%status
            return
        end if
        out%essvi_fit_rms=ssvi%rms
        out%ah_fit_rms=sqrt(sum(real(counts,dp)*ah%rms**2)/sum(counts))
        vol=sqrt(ssvi%theta(n)/t)
        if (present(mesh_vol)) vol=mesh_vol
        if (.not.ieee_is_finite(vol)) return
        if (vol<=0.or.vol>4) return

        allocate(ah_table(0:nk,0:3+n*(nt+1)),ssvi_table(0:nk,0:3+n*(nt+1)))
        ah_table(:,0:3)=0
        ah_table(0,0)=wing
        ah_table(1:n,1)=times
        rates%ends=times
        yields%ends=times
        allocate(rates%rates(n),yields%rates(n))
        ks=[(wing*(2._dp*i/nk-1),i=0,nk)]
        previous=0
        previous_logf=log(spot)
        previous_logd=0
        do b=1,n
            dt=times(b)-previous
            rates%rates(b)=(previous_logd-log(slices(b)%discount))/dt
            carry=(log(slices(b)%forward)-previous_logf)/dt
            yields%rates(b)=rates%rates(b)-carry
            ah_table(b,2)=previous_logf
            ah_table(b,3)=carry
            previous_logf=log(slices(b)%forward)
            previous_logd=log(slices(b)%discount)
            do j=0,nt
                which=0
                query=previous+dt*j/nt
                if (j==0) then
                    query=previous
                    which=1
                else if (j==nt) then
                    query=times(b)
                    which=-1
                end if
                query=max(query,short_floor)
                col=4+(b-1)*(nt+1)+j
                call ah_local_vol_row(ah%surface,query,ks,avs,st_row,which)
                if (any(st_row/=qf_ok)) then
                    out%ah_surface_status=qf_no_convergence
                    out%status=qf_no_convergence
                    return
                end if
                ah_table(:,col)=avs**2
                do i=0,nk
                    d=essvi_local_vol(ssvi,times,lo,hi,query,ks(i),which,0._dp)
                    if (d%status/=qf_ok) then
                        out%essvi_surface_status=d%status
                        out%status=d%status
                        return
                    end if
                    ssvi_table(i,col)=d%local_variance
                end do
            end do
            previous=times(b)
        end do
        ssvi_table(:,0:3)=ah_table(:,0:3)
        out%ah_surface_status=qf_ok
        allocate(out%ah_anchor(m),out%essvi_anchor(m))
        scale=prepaid(n)
        do i=1,m
            a=evaluate_andreasen_huge(ah%surface,t,slices(n)%forward,slices(n)%discount,strikes(i))
            e=evaluate_essvi(ssvi,n,log(strikes(i)/slices(n)%forward))
            if (a%status/=qf_ok.or.e%status/=qf_ok) return
            out%ah_anchor(i)=merge(a%call,a%put,side(i)==qf_call)
            out%essvi_anchor(i)=scale*merge(e%normalized_call,e%normalized_put,side(i)==qf_call)
        end do
        out%ah_euro=local_vol_strip(side,spot,strikes,t,0._dp,0._dp,coefficient,ah_table,vol,space_steps,time_steps, &
            american=.false.,concentrated=.true.,rate_path=rates,yield_path=yields,exercise=exercise)
        out%ah_berm=local_vol_strip(side,spot,strikes,t,0._dp,0._dp,coefficient,ah_table,vol,space_steps,time_steps, &
            concentrated=.true.,rate_path=rates,yield_path=yields,exercise=exercise)
        out%essvi_euro=local_vol_strip(side,spot,strikes,t,0._dp,0._dp,coefficient,ssvi_table,vol,space_steps,time_steps, &
            american=.false.,concentrated=.true.,rate_path=rates,yield_path=yields,exercise=exercise)
        out%essvi_berm=local_vol_strip(side,spot,strikes,t,0._dp,0._dp,coefficient,ssvi_table,vol,space_steps,time_steps, &
            concentrated=.true.,rate_path=rates,yield_path=yields,exercise=exercise)
        out%status=qf_ok
        do i=1,m
            do j=1,4
                select case(j)
                case(1)
                    st=out%ah_euro(i)%status
                case(2)
                    st=out%ah_berm(i)%status
                case(3)
                    st=out%essvi_euro(i)%status
                case(4)
                    st=out%essvi_berm(i)%status
                end select
                if (st==qf_ok) cycle
                out%status=st
                return
            end do
        end do
    end function

    pure real(dp) function coefficient(t,spot,table) result(vol)
        real(dp), intent(in) :: t,spot,table(0:,0:)
        real(dp) :: k,wing,start,x,y,wx,wy
        integer :: b,n,i,j,c
        n=(ubound(table,2)-3)/(nt+1)
        b=1
        do while(b<n)
            if (t<table(b,1)) exit
            b=b+1
        end do
        start=0
        if (b>1) start=table(b-1,1)
        wing=table(0,0)
        k=log(spot)-table(b,2)-table(b,3)*(t-start)
        x=nk*(1+max(-1._dp,min(1._dp,k/wing)))/2
        y=nt*max(0._dp,min(1._dp,(t-start)/(table(b,1)-start)))
        i=min(nk-1,int(x))
        j=min(nt-1,int(y))
        wx=x-i
        wy=y-j
        c=4+(b-1)*(nt+1)+j
        vol=sqrt((1-wy)*((1-wx)*table(i,c)+wx*table(i+1,c))+wy*((1-wx)*table(i,c+1)+wx*table(i+1,c+1)))
    end function
end module
