program tree_strip_prices
    use qf_equity, only: dp,qf_ok
    use qf_tree, only: tree_result,binomial_price,binomial_strip
    implicit none
    integer :: n,st,m,j,i,mode,scheme,early,steps,reps,blocks,b,l
    integer, allocatable :: sides(:)
    real(dp), allocatable :: strikes(:)
    type(tree_result), allocatable :: result(:)
    real(dp) :: s,t,r,q,v,t0,t1,times(5),tmp,sec,checksum
    read(*,*,iostat=st) n
    if (st/=0) error stop 'Expected strip count'
    if (n<1.or.n>10000) error stop 'Invalid strip count'
    print '(a)','strip,contract,seconds,price,status,exercise_now,checksum'
    do i=1,n
        read(*,*,iostat=st) mode,scheme,early,steps,m,s,t,r,q,v
        if (st/=0) error stop 'Expected MODE SCHEME AMERICAN STEPS SIZE SPOT YEARS RATE YIELD VOL'
        if (m<1.or.m>10000.or.mode<0.or.mode>2.or.early<0.or.early>1) error stop 'Invalid strip controls'
        allocate(sides(m),strikes(m),result(m))
        do j=1,m
            read(*,*,iostat=st) sides(j),strikes(j)
            if (st/=0) error stop 'Expected SIDE STRIKE'
        end do
        call price()
        sec=0
        checksum=0
        if (mode/=0.and.all(result%status==qf_ok)) then
            reps=1
            do
                call cpu_time(t0)
                do l=1,reps
                    call price()
                    checksum=checksum+result(1)%price
                end do
                call cpu_time(t1)
                if (t1-t0>=.015_dp.or.reps>=16384) exit
                reps=2*reps
            end do
            blocks=size(times)
            do b=1,blocks
                call cpu_time(t0)
                do l=1,reps
                    call price()
                    checksum=checksum+result(1)%price
                end do
                call cpu_time(t1)
                times(b)=(t1-t0)/reps
                do j=b,2,-1
                    if (times(j)>=times(j-1)) exit
                    tmp=times(j)
                    times(j)=times(j-1)
                    times(j-1)=tmp
                end do
            end do
            sec=times((blocks+1)/2)
        end if
        do j=1,m
            print '(i0,a,i0,2(a,es24.16e3),2(a,i0),a,es24.16e3)',i,',',j,',',sec,',',result(j)%price, &
                ',',result(j)%status,',',merge(1,0,result(j)%exercise_now),',',checksum
        end do
        deallocate(sides,strikes,result)
    end do
contains
    subroutine price()
        if (mode==2) then
            result=binomial_price(sides,s,strikes,t,r,q,v,steps,early==1,scheme)
        else
            result=binomial_strip(sides,s,strikes,t,r,q,v,steps,early==1,scheme)
        end if
    end subroutine price
end program
