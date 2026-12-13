module qf_brm_replay
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite,ieee_value,ieee_quiet_nan
    use qf_equity, only: dp,qf_ok,qf_invalid
    use qf_bachelier, only: normal_price,normal_result,normal_iv_band,normal_band_fit, &
        normal_quote_band,fit_normal_quote_strip
    implicit none
    private
    integer, parameter, public :: brm_not_scored=0,brm_inside=1,brm_below=2,brm_above=3
    integer, parameter, public :: brm_all_vols=1,brm_some_vols=2,brm_no_vols=3
    type, public :: brm_holdout_row
        logical :: eligible,training
        real(dp) :: price,model_lo,model_hi,distance
        integer :: coverage,envelope
    end type
    type, public :: brm_holdout_result
        type(normal_band_fit) :: fit
        integer :: status,training_strikes,training_contracts,test_strikes,test_contracts,inside,possible,universal
        real(dp) :: mean_miss,max_miss
    end type
    public :: replay_brm_strikes
contains
    pure subroutine replay_brm_strikes(side,f,k,t,df,bid,ask,ntrain,result,rows)
        integer, intent(in) :: side(:),ntrain
        real(dp), intent(in) :: f,k(:),t,df,bid(:),ask(:)
        type(brm_holdout_result), intent(out) :: result
        type(brm_holdout_row), intent(out) :: rows(size(k))
        type(normal_band_fit) :: fit
        type(normal_iv_band), allocatable :: train_bands(:)
        type(normal_iv_band) :: bands(size(k))
        logical :: eligible(size(k)),training(size(k)),seen(size(k)),unique_strike(size(k))
        real(dp) :: dist(size(k)),threshold,last,eps,nan
        type(normal_result) :: g,l,h
        integer :: i,n,s,idx
        n=size(k)
        nan=ieee_value(0._dp,ieee_quiet_nan)
        fit=normal_band_fit(nan,nan,nan,nan,nan,qf_invalid,0)
        result=brm_holdout_result(fit,qf_invalid,0,0,0,0,0,0,0,nan,nan)
        rows=brm_holdout_row(.false.,.false.,nan,nan,nan,nan,brm_not_scored,brm_not_scored)
        if (ntrain<1 .or. ntrain>=n .or. n>4096) return
        if (size(side)/=n .or. size(bid)/=n .or. size(ask)/=n) return
        if (.not. ieee_is_finite(t)) return
        if (t<=0) return
        bands=normal_quote_band(side,f,k,t,df,bid,ask)
        eligible=bands%status/=qf_invalid
        rows%eligible=eligible
        if (.not. any(eligible)) return
        dist=huge(1._dp)
        eps=1.e-10_dp*max(1._dp,abs(f),maxval(abs(k),mask=eligible))
        where (eligible) dist=abs(k-f)

        ! Select unique eligible strikes by distance only; include cutoff ties.
        ! Never let a put/call pair (or duplicate strike) leak across the split.
        seen=.not. eligible
        unique_strike=.false.
        threshold=-1
        last=-1
        s=0
        do while (any(.not. seen))
            idx=minloc(dist,dim=1,mask=.not. seen)
            if (idx<=0) exit
            if (s>=ntrain .and. dist(idx)>last+eps .and. threshold<0) threshold=last
            s=s+1
            unique_strike(idx)=.true.
            last=dist(idx)
            do i=1,n
                if (seen(i)) cycle
                if (k(i)==k(idx)) seen(i)=.true.
            end do
        end do
        if (threshold<0) return
        training=eligible .and. dist<=threshold+eps
        rows%training=training
        result%training_strikes=count(training .and. unique_strike)
        result%test_strikes=count(eligible .and. .not. training .and. unique_strike)
        result%training_contracts=count(training)
        result%test_contracts=count(eligible .and. .not. training)
        allocate(train_bands(result%training_contracts))
        call fit_normal_quote_strip(pack(side,training),f,pack(k,training),t,df, &
            pack(bid,training),pack(ask,training),fit,train_bands)
        result%fit=fit
        result%status=fit%status
        if (result%status/=qf_ok) return
        result%mean_miss=0
        result%max_miss=0
        do i=1,n
            if (.not. eligible(i) .or. training(i)) cycle
            g=normal_price(side(i),f,k(i),t,df,fit%vol)
            l=normal_price(side(i),f,k(i),t,df,fit%lo)
            h=normal_price(side(i),f,k(i),t,df,fit%hi)
            rows(i)%price=g%price
            rows(i)%model_lo=l%price
            rows(i)%model_hi=h%price
            rows(i)%distance=max(0._dp,bid(i)-g%price,g%price-ask(i))
            eps=32*epsilon(1._dp)*max(abs(ask(i)),abs(g%price),tiny(1._dp))
            rows(i)%coverage=brm_inside
            if (g%price<bid(i)-eps) rows(i)%coverage=brm_below
            if (g%price>ask(i)+eps) rows(i)%coverage=brm_above
            rows(i)%envelope=brm_no_vols
            if (h%price>=bid(i)-eps .and. l%price<=ask(i)+eps) rows(i)%envelope=brm_some_vols
            if (l%price>=bid(i)-eps .and. h%price<=ask(i)+eps) rows(i)%envelope=brm_all_vols
            if (rows(i)%coverage==brm_inside) result%inside=result%inside+1
            if (rows(i)%envelope/=brm_no_vols) result%possible=result%possible+1
            if (rows(i)%envelope==brm_all_vols) result%universal=result%universal+1
            result%mean_miss=result%mean_miss+rows(i)%distance
            result%max_miss=max(result%max_miss,rows(i)%distance)
        end do
        result%mean_miss=result%mean_miss/result%test_contracts
    end subroutine
end module qf_brm_replay
