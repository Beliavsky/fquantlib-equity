program local_vol_cash_demo
    use qf_equity, only: qf_ok
    use qf_local_vol_cash_demo, only: run_local_vol_cash_demo,local_vol_cash_report,cash_demo_side,cash_demo_strikes
    implicit none
    type(local_vol_cash_report) :: out
    integer :: j
    out=run_local_vol_cash_demo(1000,1600)
    if (out%status/=qf_ok) error stop 'local-vol cash demo failed'
    print '(a)','side,strike,european,bermudan_before,bermudan_after,american,expiry_before,expiry_after'
    do j=1,size(cash_demo_side)
        write(*,'(i0,7(a,f12.6))') cash_demo_side(j),',',cash_demo_strikes(j),',',out%european(j)%price, &
            ',',out%pre(j)%price,',',out%post(j)%price,',',out%american(j)%price, &
            ',',out%expiry_pre(j)%price,',',out%expiry_post(j)%price
    end do
end program local_vol_cash_demo
