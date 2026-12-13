! Prices generated independently by tools/generate_one_cash_calibration_fixture.py.
module qf_cash_calibration_demo
    use qf_equity, only: dp,qf_ok,qf_invalid,qf_call,qf_put
    use qf_cash_calibration, only: one_cash_model,one_cash_fit,cash_calibration_quote,fit_one_cash_model, &
        one_cash_european,reprice_one_cash_fd,cash_bid_ask_quote,one_cash_band_fit, &
        cash_quote_check,fit_one_cash_bid_ask,check_one_cash_quote
    use qf_fd, only: fd_result
    implicit none
    private
    type(one_cash_model), parameter :: setup=one_cash_model(100._dp,.08_dp,.01_dp,.125_dp,.375_dp,10._dp,.14_dp, &
        .30_dp,.35_dp,.18_dp)
    type(cash_calibration_quote), parameter :: train(*)=[ &
        cash_calibration_quote(-1,95.0_dp,0.08_dp,0.388288861919_dp,.false.), &
        cash_calibration_quote(1,105.0_dp,0.08_dp,0.655155824448_dp,.false.), &
        cash_calibration_quote(1,97.0_dp,0.125_dp,4.979304935156_dp,.false.), &
        cash_calibration_quote(-1,112.0_dp,0.125_dp,11.192213480638_dp,.false.), &
        cash_calibration_quote(-1,91.0_dp,0.25_dp,0.938233350538_dp,.false.), &
        cash_calibration_quote(1,110.0_dp,0.25_dp,1.675431300415_dp,.false.), &
        cash_calibration_quote(-1,92.0_dp,0.375_dp,1.725867243469_dp,.true.), &
        cash_calibration_quote(1,108.0_dp,0.375_dp,3.477027197677_dp,.true.), &
        cash_calibration_quote(-1,83.0_dp,0.375_dp,1.949098336738_dp,.false.), &
        cash_calibration_quote(1,98.0_dp,0.375_dp,3.477027199299_dp,.false.), &
        cash_calibration_quote(1,108.0_dp,0.375_dp,1.420891107225_dp,.false.), &
        cash_calibration_quote(-1,92.0_dp,0.375_dp,5.186501972802_dp,.false.), &
        cash_calibration_quote(-1,85.0_dp,0.55_dp,3.263530634941_dp,.false.), &
        cash_calibration_quote(1,106.0_dp,0.55_dp,2.993487909517_dp,.false.), &
        cash_calibration_quote(-1,99.0_dp,0.75_dp,10.293002151339_dp,.false.), &
        cash_calibration_quote(1,116.0_dp,0.75_dp,2.480022014052_dp,.false.)]
    type(cash_calibration_quote), parameter :: held(*)=[ &
        cash_calibration_quote(-1,98.0_dp,0.08_dp,1.081152482986_dp,.false.), &
        cash_calibration_quote(1,103.0_dp,0.125_dp,1.782817561474_dp,.false.), &
        cash_calibration_quote(-1,100.0_dp,0.25_dp,3.531096843826_dp,.false.), &
        cash_calibration_quote(1,115.0_dp,0.25_dp,0.907209647658_dp,.false.), &
        cash_calibration_quote(1,100.0_dp,0.375_dp,6.843007092746_dp,.true.), &
        cash_calibration_quote(-1,100.0_dp,0.375_dp,4.261858200679_dp,.true.), &
        cash_calibration_quote(1,100.0_dp,0.375_dp,2.905610124027_dp,.false.), &
        cash_calibration_quote(-1,100.0_dp,0.375_dp,10.028916567446_dp,.false.), &
        cash_calibration_quote(1,94.0_dp,0.55_dp,6.825117651664_dp,.false.), &
        cash_calibration_quote(-1,103.0_dp,0.65_dp,12.632950970516_dp,.false.), &
        cash_calibration_quote(1,100.0_dp,0.75_dp,6.288313653430_dp,.false.), &
        cash_calibration_quote(-1,112.0_dp,0.75_dp,19.044081497851_dp,.false.)]
    type, public :: one_cash_demo_result
        type(one_cash_fit) :: fit
        type(cash_calibration_quote) :: quotes(size(held))
        real(dp) :: analytic(size(held)),fd(size(held)),fd_refined(size(held)),wrong_convention_rms
        real(dp) :: cash_identity_error
        integer :: status=qf_invalid
    end type
    type, public :: one_cash_band_demo_result
        type(one_cash_band_fit) :: fit,wide,conflict
        type(cash_quote_check) :: holdout(size(held)),bad_holdout
    end type
    public :: one_cash_roundtrip,one_cash_band_roundtrip
contains
    pure function one_cash_band_roundtrip() result(out)
        type(one_cash_band_demo_result) :: out
        type(cash_bid_ask_quote) :: bands(size(train)),wide(size(train)),holdout(size(held))
        type(cash_bid_ask_quote) :: bad
        type(cash_calibration_quote) :: z
        integer :: i
        do i=1,size(train)
            z=train(i)
            bands(i)=cash_bid_ask_quote(z%side,z%strike,z%t,max(0._dp,z%price-.017_dp), &
                z%price+.023_dp,z%before_cash)
        end do
        wide=bands
        wide%bid=max(0._dp,train%price-.25_dp)
        wide%ask=train%price+.25_dp
        out%fit=fit_one_cash_bid_ask(setup,bands)
        out%wide=fit_one_cash_bid_ask(setup,wide)
        ! One duplicate series with disjoint bounds. Minimum widening is
        ! exactly half the gap if the remaining quotes allow the compromise.
        bad=bands(3)
        bad%bid=bands(3)%ask+.02_dp
        bad%ask=bad%bid+.04_dp
        out%conflict=fit_one_cash_bid_ask(setup,[bands,bad])
        ! Whole expiry/strike pairs were kept out in both rights.
        do i=1,size(held)
            z=held(i)
            if (any(train%strike==z%strike .and. train%t==z%t)) return
            holdout(i)=cash_bid_ask_quote(z%side,z%strike,z%t,max(0._dp,z%price-.04_dp), &
                z%price+.04_dp,z%before_cash)
        end do
        out%holdout=check_one_cash_quote(out%fit%model,holdout)
        holdout(1)%bid=holdout(1)%bid+.20_dp
        holdout(1)%ask=holdout(1)%ask+.20_dp
        out%bad_holdout=check_one_cash_quote(out%fit%model,holdout(1))
    end function one_cash_band_roundtrip

    pure function one_cash_roundtrip() result(out)
        type(one_cash_demo_result) :: out
        type(one_cash_fit) :: wrong
        type(cash_calibration_quote) :: mislabeled(size(train)),z
        type(fd_result) :: price(1)
        real(dp) :: k,a,b,t
        integer :: j,side

        ! Check that each held-out expiry/strike pair was removed in both rights.
        do j=1,size(held)
            if (any(train%strike==held(j)%strike .and. train%t==held(j)%t)) return
        end do
        out%fit=fit_one_cash_model(setup,train)
        out%status=out%fit%status
        if (out%status/=qf_ok) return
        mislabeled=train
        where (mislabeled%before_cash) mislabeled%before_cash=.false.
        wrong=fit_one_cash_model(setup,mislabeled)
        out%status=wrong%status
        if (out%status/=qf_ok) return
        out%wrong_convention_rms=wrong%rms(2)
        out%quotes=held
        do j=1,size(held)
            z=held(j)
            associate(m=>out%fit%model)
                out%analytic(j)=one_cash_european(m,z%side,z%strike,z%t,z%before_cash)
                price=reprice_one_cash_fd(m,[z%side],[z%strike],z%t,440,720,z%before_cash)
                out%status=price(1)%status
                if (out%status/=qf_ok) return
                out%fd(j)=price(1)%price
                price=reprice_one_cash_fd(m,[z%side],[z%strike],z%t,1100,1600,z%before_cash)
                out%status=price(1)%status
                if (out%status/=qf_ok) return
                out%fd_refined(j)=price(1)%price
            end associate
        end do
        out%cash_identity_error=0
        t=setup%ex_date
        do side=qf_call,qf_put,-2
            do j=1,5
                k=70+10*j
                a=one_cash_european(out%fit%model,side,k,t,.false.)
                b=one_cash_european(out%fit%model,side,k+setup%cash,t,.true.)
                if (side==qf_put) b=b-one_cash_european(out%fit%model,qf_put,setup%cash,t,.true.)
                out%cash_identity_error=max(out%cash_identity_error,abs(a-b))
            end do
        end do
    end function one_cash_roundtrip
end module qf_cash_calibration_demo
