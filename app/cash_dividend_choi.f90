program cash_dividend_choi
    use qf_equity, only: dp
    use qf_cash_choi
    implicit none
    type(choi_cash_schedule) :: sched
    type(choi_cash_result) :: out
    integer :: ns,i,j,n,side,model,status,budget
    real(dp) :: s,k,t,r,q,vol,cash(1024),times(1024),effort
    read(*,*,iostat=status) ns,effort,budget
    if (status/=0.or.ns<1.or.ns>1000000) error stop 'Expected CASES EFFORT NODE_BUDGET'
    print '(a)','case,price,nodes,status'
    do i=1,ns
        read(*,*,iostat=status) side,model,s,k,t,r,q,vol,n
        if (status/=0) error stop 'Expected SIDE MODEL SPOT STRIKE YEARS RATE YIELD VOL CASH_COUNT'
        if (n<0.or.n>size(times).or.model<0.or.model>2) error stop 'Invalid cash count or model'
        do j=1,n
            read(*,*,iostat=status) times(j),cash(j)
            if (status/=0) error stop 'Expected CASH_TIME AMOUNT'
        end do
        sched=prepare_choi_cash(t,r,q,vol,times(:n),cash(:n))
        out=cash_dividend_choi_price(sched,side,s,k,model==1,effort,budget,zero_floor=model==2)
        print '(i0,a,es24.16e3,2(a,i0))',i,',',out%price,',',out%nodes,',',out%status
    end do
end program
