! Compare early-exercise premiums while keeping European repricing visible.
module qf_slv_exercise_compare
    use, intrinsic :: ieee_arithmetic, only: ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_call,qf_put,qf_ok,qf_invalid
    use qf_heston, only: heston_parameters
    use qf_heston_leverage, only: heston_leverage_surface,make_heston_leverage,valid_heston_leverage
    use qf_exercise, only: exercise_schedule
    use qf_fd, only: fd_result,local_vol_fd_price_with_context
    use qf_heston_fd, only: heston_fd_result,heston_slv_fd_price_strip
    implicit none
    private
    type, public :: slv_exercise_comparison
        real(dp) :: local_european,local_bermudan,slv_european,slv_bermudan
        real(dp) :: local_premium,slv_premium
        integer :: status
    end type
    public :: compare_slv_exercise
contains
    pure function compare_slv_exercise(side,spot,k,t,r,q,p,lev,exercise,target_times,target_spots,target_vol, &
                                       slv_nx,slv_nv,lv_nx,steps) result(out)
        integer, intent(in) :: side(:),slv_nx,slv_nv,lv_nx,steps
        real(dp), intent(in) :: spot,k(:),t,r,q,target_times(:),target_spots(:),target_vol(:,:)
        type(heston_parameters), intent(in) :: p
        type(heston_leverage_surface), intent(in) :: lev
        type(exercise_schedule), intent(in) :: exercise
        type(slv_exercise_comparison) :: out(size(k))
        type(heston_leverage_surface) :: target
        type(fd_result) :: a,b
        type(heston_fd_result), allocatable :: x(:),y(:)
        real(dp), allocatable :: context(:,:)
        integer, allocatable :: ids(:)
        real(dp) :: nv,mesh
        integer :: s,j,i,nt,ns,m,st
        nv=ieee_value(0._dp,ieee_quiet_nan)
        out=slv_exercise_comparison(nv,nv,nv,nv,nv,nv,qf_invalid)
        if (size(side)/=size(k).or.size(k)==0) return
        if (.not.valid_heston_leverage(lev)) return
        target=make_heston_leverage(target_times,target_spots,target_vol)
        if (.not.valid_heston_leverage(target)) return
        nt=size(target_times)
        ns=size(target_spots)
        allocate(context(nt+1,ns+1))
        context(1,1)=0
        context(2:,1)=target_times
        context(1,2:)=target_spots
        context(2:,2:)=target_vol
        mesh=maxval(target_vol)
        do s=qf_put,qf_call,2
            m=count(side==s)
            if (m==0) cycle
            ids=pack([(i,i=1,size(k))],side==s)
            allocate(x(m),y(m))
            call heston_slv_fd_price_strip(s,spot,k(ids),t,r,q,p,lev,x,slv_nx,slv_nv,steps)
            call heston_slv_fd_price_strip(s,spot,k(ids),t,r,q,p,lev,y,slv_nx,slv_nv,steps,exercise=exercise)
            do i=1,m
                j=ids(i)
                st=x(i)%status
                if (st==qf_ok) st=y(i)%status
                out(j)%status=st
                if (st/=qf_ok) cycle
                a=local_vol_fd_price_with_context(s,spot,k(j),t,r,q,local_table,context,mesh,lv_nx,steps, &
                                                  american=.false.,concentrated=.true.)
                b=local_vol_fd_price_with_context(s,spot,k(j),t,r,q,local_table,context,mesh,lv_nx,steps,concentrated=.true., &
                                                  exercise=exercise)
                st=a%status
                if (st==qf_ok) st=b%status
                out(j)%status=st
                if (st/=qf_ok) cycle
                out(j)=slv_exercise_comparison(a%price,b%price,x(i)%price,y(i)%price, &
                                                b%price-a%price,y(i)%price-x(i)%price,qf_ok)
            end do
            deallocate(x,y)
        end do
    end function

    pure function local_table(time,spot,context) result(value)
        real(dp), intent(in) :: time,spot,context(:,:)
        real(dp) :: value,a,b
        integer :: i,j,l,m
        call locate(context(2:,1),time,i,j,a)
        call locate(context(1,2:),spot,l,m,b)
        value=(1-b)*((1-a)*context(i+1,l+1)+a*context(j+1,l+1)) &
                  +b*((1-a)*context(i+1,m+1)+a*context(j+1,m+1))
    end function

    pure subroutine locate(x,q,lo,hi,w)
        real(dp), intent(in) :: x(:),q
        integer, intent(out) :: lo,hi
        real(dp), intent(out) :: w
        integer :: m
        lo=1
        hi=size(x)
        w=0
        if (q<=x(1))then
            hi=1
        else if(q>=x(hi))then
            lo=hi
        else
            do while (hi-lo>1)
                m=(lo+hi)/2
                if (q<x(m))then
                    hi=m
                else
                    lo=m
                end if
            end do
            w=(q-x(lo))/(x(hi)-x(lo))
        end if
    end subroutine
end module qf_slv_exercise_compare
