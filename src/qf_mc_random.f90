module qf_mc_random
    use, intrinsic :: iso_fortran_env, only: int64
    use qf_equity, only: dp
    implicit none
    private
    integer(int64), parameter, public :: mc_seed_limit=2_int64**32
    integer(int64), parameter :: word=mc_seed_limit,mask32=word-1,mask16=2_int64**16-1
    integer(int64), parameter :: philox_m=int(z'D256D193',int64),philox_w=int(z'9E3779B9',int64)
    real(dp), parameter :: two_pi=2*acos(-1._dp)
    public :: counter_normal,counter_pair,counter_uniform
contains
    ! Philox2x32-10, with distinct counter domains for each consumer.
    ! Copyright 2010-2012, D. E. Shaw Research. See licenses/random123-philox.txt.
    ! Split the unsigned 32x32 multiply into 16-bit limbs: no signed overflow.
    pure elemental subroutine philox(index,domain,seed,x,y)
        integer(int64), intent(in) :: index,domain,seed
        integer(int64), intent(out) :: x,y
        integer(int64) :: key,low,product
        integer :: i
        x=index
        y=domain
        key=seed
        do i=1,10
            low=philox_m*iand(x,mask16)
            product=philox_m*shiftr(x,16)+shiftr(low,16)
            x=ieor(ieor(shiftr(product,16),y),key)
            y=ior(shiftl(iand(product,mask16),16),iand(low,mask16))
            key=iand(key+philox_w,mask32)
        end do
    end subroutine philox

    pure elemental function counter_uniform(index,domain,seed) result(u)
        integer(int64), intent(in) :: index,domain,seed
        real(dp) :: u
        integer(int64) :: x,y
        call philox(index,domain,seed,x,y)
        u=(real(x,dp)+0.5_dp)/real(word,dp)
    end function counter_uniform

    pure elemental subroutine counter_pair(index,domain,seed,first,second)
        integer(int64), intent(in) :: index,domain,seed
        real(dp), intent(out) :: first,second
        real(dp) :: u,v,r,phase
        integer(int64) :: x,y
        call philox(index,domain,seed,x,y)
        u=(real(x,dp)+0.5_dp)/real(word,dp)
        v=(real(y,dp)+0.5_dp)/real(word,dp)
        r=sqrt(-2*log(u))
        phase=two_pi*v
        first=r*cos(phase)
        second=r*sin(phase)
    end subroutine counter_pair

    pure elemental function counter_normal(index,domain,seed) result(z)
        integer(int64), intent(in) :: index,domain,seed
        real(dp) :: z,unused
        call counter_pair(index,domain,seed,z,unused)
    end function counter_normal

end module qf_mc_random
