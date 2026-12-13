program test_ah_bermudan_compare
    use qf_equity, only: dp,qf_ok,qf_call,qf_put,qf_invalid,black_price
    use qf_andreasen_huge, only: ah_slice,ah_surface,ah_price,ah_build,evaluate_andreasen_huge,ah_local_vol_row
    use qf_ah_bermudan_compare, only: ah_bermudan_result,compare_ah_bermudan
    use qf_fd, only: fd_result,finite_difference_price
    use qf_discount, only: forward_path
    use qf_exercise, only: exercise_schedule,make_exercise_schedule
    implicit none
    type(ah_slice) :: slices(3)
    type(ah_bermudan_result) :: out
    type(ah_surface) :: surface
    type(ah_price) :: a
    type(fd_result) :: exact
    type(forward_path) :: r,q
    type(exercise_schedule) :: sched
    real(dp), parameter :: spot=100._dp,sigma=.23_dp,times(*)=[.25_dp,.50_dp,.75_dp], &
        f(*)=[100.9_dp,101.5_dp,102.2_dp],d(*)=[.989_dp,.977_dp,.965_dp],ks(*)=[94._dp,108._dp]
    integer, parameter :: side(*)=[qf_put,qf_call]
    real(dp) :: rel(13),batch(3),kl(3),left(3)
    integer :: i,j,status(3),st
    rel=[(exp(.03_dp*(i-7)),i=1,13)]
    do i=1,3
        slices(i)%time=times(i)
        slices(i)%forward=f(i)
        slices(i)%discount=d(i)
        slices(i)%strikes=f(i)*rel
        slices(i)%calls=black_price(qf_call,f(i),f(i)*rel,d(i),sigma*sqrt(times(i)))
    end do
    surface=ah_build(slices,reshape([(sigma,i=1,39)],[13,3]),1025)
    kl=[-.1_dp,0._dp,.1_dp]
    call ah_local_vol_row(surface,.25_dp,kl,batch,status)
    call must(all(status==qf_ok),'AH native batched row')
    do i=1,3
        a=evaluate_andreasen_huge(surface,.25_dp,f(1),d(1),f(1)*exp(kl(i)))
        call must(a%local_status==qf_ok.and.abs(a%local_vol-batch(i))<2.e-12_dp,'Batched row equals native adapter')
    end do
    call ah_local_vol_row(surface,.25_dp,kl,left,status,-1)
    call must(all(status==qf_ok).and.maxval(abs(left-batch))>.01_dp,'Left slab endpoint independent of right')
    out=compare_ah_bermudan(slices,spot,side,ks,[.25_dp],.035_dp,.20_dp,400,650,1025,sigma)
    call must(out%status==qf_ok,'Both local vol fits and FD rollbacks')
    call must(maxval(abs(out%ah_euro%price-out%ah_anchor))<.15_dp,'AH European repricing guard')
    call must(maxval(abs(out%essvi_euro%price-out%essvi_anchor))<.01_dp,'Black repricing guard')
    r=forward_path(times,-log(d/[1._dp,d(:2)])/.25_dp)
    q=forward_path(times,r%rates-log(f/[spot,f(:2)])/.25_dp)
    call make_exercise_schedule([.25_dp],sched,st)
    call must(st==qf_ok,'Exercise schedule')
    do j=1,2
        exact=finite_difference_price(side(j),spot,ks(j),times(3),0._dp,0._dp,sigma,640,1000, &
            rate_path=r,yield_path=q,concentrated=.true.,exercise=sched)
        call must(exact%status==qf_ok.and.abs(exact%price-out%essvi_berm(j)%price)<.004_dp,'Black Bermudan baseline')
        call must(out%essvi_berm(j)%price>=out%essvi_euro(j)%price-1.e-8_dp,'Exercise ordering eSSVI')
        call must(out%ah_berm(j)%price>=out%ah_euro(j)%price-1.e-8_dp,'Exercise ordering AH')
    end do
    out=compare_ah_bermudan(slices,spot,side,ks,[.25_dp],.25_dp,.20_dp,400,650)
    call must(out%status==qf_invalid,'Invalid short-time floor')
    print '(a)','Shared local-vol Bermudan comparison passed.'
contains
    subroutine must(ok,label)
        logical, intent(in) :: ok
        character(*), intent(in) :: label
        if (.not.ok) error stop label
    end subroutine
end program
