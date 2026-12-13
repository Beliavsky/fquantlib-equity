program american_qdfp_iv_benchmark
    use qf_equity, only: dp,qf_call,qf_ok,qf_at_lower,qf_outside_bounds,qf_ill_conditioned
    use qf_qdfp_iv
    implicit none
    integer, parameter :: n=297
    type :: option
        integer :: side,days,group
        real(dp) :: s,k,t,r,q,v,ref,slope
    end type
    type(option) :: row(n)
    type(qdfp_iv_result) :: warm(n),cold(n),tight(n),tmp
    integer :: unit,i,st,nshared
    real(dp) :: ignored(3),elapsed(2),acc,worst_common,worst_tight,width
    logical :: common(n),reference_ok(n),informative(n)

    open(newunit=unit,file='fixtures/american_ju_zhong_quantlib_144.csv',status='old',action='read')
    read(unit,*)
    do i=1,n
        associate(x=>row(i))
            read(unit,*,iostat=st) x%side,x%s,x%k,x%days,x%r,x%q,x%v,x%group,ignored,x%ref,x%slope
            if (st/=0) error stop 'invalid American benchmark fixture'
            x%t=x%days/365._dp
            x%ref=max(x%ref,max(0._dp,x%side*(x%s-x%k)))
        end associate
    end do
    close(unit)
    do i=1,n
        warm(i)=solve(row(i),.true.)
        cold(i)=solve(row(i),.false.)
        associate(x=>row(i))
            tight(i)=qdfp_implied_vol(x%side,x%s,x%k,x%t,x%r,x%q,x%ref, &
                seeded=.false.,vol_tol=1.e-6_dp,price_tol=1.e-8_dp)
        end associate
    end do
    common=warm%status==qf_ok.and.cold%status==qf_ok
    reference_ok=common.and.tight%status==qf_ok
    informative=row%slope>=1
    nshared=count(common)
    if (nshared==0.or..not.any(reference_ok)) error stop 'empty fixed-point comparison'
    worst_common=0
    worst_tight=0
    width=0
    do i=1,n
        associate(w=>warm(i),c=>cold(i),f=>tight(i),x=>row(i))
            if (w%status==qf_ok) then
                if (w%price_lo>x%ref+1.e-12_dp.or.w%price_hi<x%ref-1.e-12_dp) error stop 'price bracket'
                width=max(width,w%vol_hi-w%vol_lo)
            end if
            if (common(i)) worst_common=max(worst_common,abs(w%vol-c%vol))
            if (reference_ok(i)) worst_tight=max(worst_tight,abs(w%vol-f%vol))
        end associate
    end do
    if (width>.00050001_dp.or.worst_tight>.0002511_dp.or.worst_common>.00050001_dp) error stop 'IV brackets disagree'
    acc=0
    elapsed(1)=timing(.true.,acc)
    elapsed(2)=timing(.false.,acc)
    print '(a)', 'Same 297 QuantLib high-precision fixed-point synthetic quotes, native QdFp inversions'
    print '(a)', 'route,success,lower_bound,outside,ill_conditioned,other,evals,mean_evals,CPU_us'
    call summary('seeded',warm,elapsed(1))
    call summary('cold',cold,elapsed(2))
    call summary('tight reference',tight,0._dp)
    print '(a,i0,a,i0,a,i0)', 'Seed confirmed: ', count(warm%route==qdiv_seed_confirmed), &
        '; seed then full: ', count(warm%route==qdiv_seed_then_full),'; no seed tried: ',count(warm%route==qdiv_full)
    print '(a,i0,a,i0,a,i0)', 'Common successes: ',nshared,', also tight success: ',count(reference_ok), &
        ', common with external slope >= 1: ',count(common.and.informative)
    print '(a,3es15.6)', 'Max errors in vol points: warm vs cold, warm vs tight, warm interval width', &
        100*[worst_common,worst_tight,width]
    print '(a,2f12.5)', 'Native mean evaluations on common successes: ', &
        real(sum(warm%positive_vol_evals,mask=common),dp)/nshared,real(sum(cold%positive_vol_evals,mask=common),dp)/nshared
    print '(a,2f12.5)', 'Native mean evaluations on common calls with nonzero yield and puts with nonzero rate: ', &
        mean_active(warm,common),mean_active(cold,common)
    print '(a,f14.4)', 'Timing checksum: ',acc
contains
    pure elemental function solve(c,seeded) result(out)
        type(option), intent(in) :: c
        logical, intent(in) :: seeded
        type(qdfp_iv_result) :: out
        out=qdfp_implied_vol(c%side,c%s,c%k,c%t,c%r,c%q,c%ref,seeded=seeded)
    end function

    pure function mean_active(y,valid) result(v)
        type(qdfp_iv_result), intent(in) :: y(:)
        logical, intent(in) :: valid(:)
        real(dp) :: v
        logical :: active(n)
        active=valid.and.((row%side==qf_call.and.row%q>0).or.(row%side/=qf_call.and.row%r>0))
        v=0
        if (any(active)) v=real(sum(y%positive_vol_evals,mask=active),dp)/count(active)
    end function

    real(dp) function timing(seeded,acc) result(median)
        logical, intent(in) :: seeded
        real(dp), intent(inout) :: acc
        integer, parameter :: repeats=8
        integer :: trial,j,k,l,h
        real(dp) :: begin,done,tm(5),x
        do trial=1,5
            call cpu_time(begin)
            do k=1,repeats
                do j=1,n
                    h=mod(j+k-2,n)+1
                    tmp=solve(row(h),seeded)
                    if (tmp%status==qf_ok) acc=acc+tmp%vol
                    acc=acc+tmp%positive_vol_evals
                end do
            end do
            call cpu_time(done)
            tm(trial)=(done-begin)*1.e6_dp/(n*repeats)
        end do
        do k=1,3
            l=minloc(tm(k:),dim=1)+k-1
            x=tm(k); tm(k)=tm(l); tm(l)=x
        end do
        median=tm(3)
    end function

    subroutine summary(label,v,cpu)
        character(*), intent(in) :: label
        type(qdfp_iv_result), intent(in) :: v(:)
        real(dp), intent(in) :: cpu
        integer :: ok,flat,outside,ill,other
        ok=count(v%status==qf_ok)
        flat=count(v%status==qf_at_lower)
        outside=count(v%status==qf_outside_bounds)
        ill=count(v%status==qf_ill_conditioned)
        other=n-ok-flat-outside-ill
        print '(a,6(",",i0),2(",",f12.5))',label,ok,flat,outside,ill,other,sum(v%positive_vol_evals), &
            real(sum(v%positive_vol_evals),dp)/n,cpu
    end subroutine
end program
