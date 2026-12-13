program one_cash_calibration_demo
    use qf_equity, only: qf_ok
    use qf_cash_calibration_demo, only: one_cash_demo_result,one_cash_roundtrip
    implicit none
    type(one_cash_demo_result) :: out
    integer :: j

    out=one_cash_roundtrip()
    if (out%status/=qf_ok) error stop 'one-cash round-trip failed'
    print '(a,3f12.8)','Core, wing and after-drop volatility: ',out%fit%model%core_vol,out%fit%model%wing_vol,out%fit%model%post_vol
    print '(a,3es13.5)','Training RMS by stage: ',out%fit%rms
    print '(a,es13.5)','Middle-stage RMS if pre-drop quotes are mislabeled: ',out%wrong_convention_rms
    print '(a,3es13.5)','Held-out max errors (conditional pricing, FD 440x720, FD 1100x1600): ', &
        maxval(abs(out%analytic-out%quotes%price)),maxval(abs(out%fd-out%quotes%price)), &
        maxval(abs(out%fd_refined-out%quotes%price))
    print '(a)','side,strike,expiry,before_drop,oracle,conditional,fd,fd_refined'
    do j=1,size(out%quotes)
        associate(z=>out%quotes(j))
            write(*,'(i0,2(a,f10.4),a,l1,4(a,f13.8))') z%side,',',z%strike,',',z%t,',',z%before_cash, &
                ',',z%price,',',out%analytic(j),',',out%fd(j),',',out%fd_refined(j)
        end associate
    end do
end program one_cash_calibration_demo
