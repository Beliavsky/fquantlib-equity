program essvi_short_end_demo
    use qf_equity, only: qf_ok
    use qf_essvi_short_end_demo, only: short_end_demo,short_end_demo_result
    use qf_dupire, only: dupire_status_name
    implicit none
    type(short_end_demo_result) :: out
    out=short_end_demo()
    if (out%status/=qf_ok) then
        print '(a)',dupire_status_name(out%status)
        error stop 'Short-end eSSVI demo failed'
    end if
    print '(a,es13.5)','Synthetic price fit RMS: ',out%fit_rms
    print '(a)','Clock order: earlier, linear, later'
    print '(a,3es13.5)','European fitted-smile max error, 240: ',out%max_error(1,:)
    print '(a,3es13.5)','European fitted-smile max error, 720: ',out%max_error(2,:)
    print '(a,3f12.6)','Flat-smile European witness: ',out%european
    print '(a,3f12.6)','Flat-smile Bermudan witness: ',out%bermudan
end program
