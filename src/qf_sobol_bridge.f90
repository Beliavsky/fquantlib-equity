! Targeted QuantLib v1.44 port. See licenses/quantlib-sobol.txt.
module qf_sobol_bridge
    use iso_fortran_env, only: int64
    use qf_equity, only: dp,qf_ok,qf_invalid,normal_quantile
    use qf_sobol_directions, only: direction,sobol_dim_max
    implicit none
    private
    integer(int64), parameter :: word=2_int64**32,mask=word-1,m16=65535_int64
    integer, parameter, public :: sobol_max_dimension=sobol_dim_max
    type, public :: sobol_plan
        private
        integer :: dim=0
        integer(int64) :: seed0=0
        integer(int64), allocatable :: seed(:),lut(:,:,:)
    end type
    type, public :: bridge_plan
        private
        integer :: n=0
        integer, allocatable :: k(:),left(:),right(:)
        real(dp), allocatable :: rw(:),sd(:)
    end type
    public :: make_sobol,sobol_reseed,sobol_words,sobol_gaussians,make_bridge,bridge_increments
contains
    pure subroutine make_sobol(p,dim,seed,status)
        type(sobol_plan), intent(out) :: p
        integer, intent(in) :: dim
        integer(int64), intent(in) :: seed
        integer, intent(out) :: status
        integer :: byte,j,k
        status=qf_invalid
        if (dim<1 .or. dim>sobol_dim_max .or. seed<1 .or. seed>=word) return
        p%dim=dim
        allocate(p%lut(dim,0:255,4),p%seed(dim))
        p%lut(:,0,:)=0
        do byte=1,4
            do j=1,255
                k=trailz(j)
                p%lut(:,j,byte)=ieor(p%lut(:,ibclr(j,k),byte),direction(:dim,8*(byte-1)+k+1))
            end do
        end do
        call sobol_reseed(p,seed,status)
    end subroutine

    pure subroutine sobol_reseed(p,seed,status)
        type(sobol_plan), intent(inout) :: p
        integer(int64), intent(in) :: seed
        integer, intent(out) :: status
        integer(int64) :: group((p%dim+3)/4),s
        integer :: i,j,k
        status=qf_invalid
        if (p%dim==0 .or. seed<1 .or. seed>=word) return
        call mt_first_words(seed,group)
        p%seed0=group(1)
        k=0
        do i=1,size(group)
            s=group(i)
            do j=0,3
                if (k==p%dim) exit
                s=hash_mix(add64(s,int(z'9E3779B9',int64)+j))
                k=k+1
                p%seed(k)=iand(s,mask)
            end do
        end do
        status=qf_ok
    end subroutine

    pure subroutine sobol_words(p,index,out,status)
        type(sobol_plan), intent(in) :: p
        integer(int64), intent(in) :: index
        integer(int64), intent(out) :: out(:)
        integer, intent(out) :: status
        integer(int64) :: n
        integer :: i,c(4)
        status=qf_invalid
        if (p%dim==0 .or. size(out)/=p%dim .or. index<0 .or. index>=word-1) return
        n=iand(nested(index,p%seed0)+1,mask)  ! QuantLib Sobol skipTo uses skip+1, with unsigned wrap.
        do i=1,4
            c(i)=int(ibits(n,8*(i-1),8))
        end do
        out=ieor(ieor(p%lut(:,c(1),1),p%lut(:,c(2),2)),ieor(p%lut(:,c(3),3),p%lut(:,c(4),4)))
        out=nested(out,p%seed)
        status=qf_ok
    end subroutine

    pure subroutine sobol_gaussians(p,index,z,status)
        type(sobol_plan), intent(in) :: p
        integer(int64), intent(in) :: index
        real(dp), intent(out) :: z(:)
        integer, intent(out) :: status
        integer(int64) :: values(size(z))
        call sobol_words(p,index,values,status)
        if (status/=qf_ok) return
        z=normal_quantile((real(values,dp)+.5_dp)/real(word,dp))
    end subroutine

    pure elemental integer(int64) function reverse32(x) result(y)
        integer(int64), intent(in) :: x
        integer(int64), parameter :: a=int(z'55555555',int64),b=int(z'33333333',int64),c=int(z'0F0F0F0F',int64), &
            d=int(z'00FF00FF',int64)
        y=ior(shiftl(iand(x,a),1),iand(shiftr(x,1),a))
        y=ior(shiftl(iand(y,b),2),iand(shiftr(y,2),b))
        y=ior(shiftl(iand(y,c),4),iand(shiftr(y,4),c))
        y=ior(shiftl(iand(y,d),8),iand(shiftr(y,8),d))
        y=ior(shiftl(iand(y,m16),16),shiftr(y,16))
    end function

    pure elemental integer(int64) function mul32(a,b) result(z)
        integer(int64), intent(in) :: a,b
        z=iand(iand(a,m16)*b+shiftl(iand(shiftr(a,16)*b,m16),16),mask)
    end function

    pure elemental integer(int64) function nested(x,seed) result(z)
        integer(int64), intent(in) :: x,seed
        z=iand(reverse32(x)+seed,mask)
        z=ieor(z,mul32(z,int(z'6C50B47C',int64)))
        z=ieor(z,mul32(z,int(z'B82F1E52',int64)))
        z=ieor(z,mul32(z,int(z'C7AFE638',int64)))
        z=ieor(z,mul32(z,int(z'8D22F6E6',int64)))
        z=reverse32(z)
    end function

    pure elemental integer(int64) function add64(a,b) result(v)
        integer(int64), intent(in) :: a,b
        integer(int64) :: lo,hi
        lo=iand(a,mask)+iand(b,mask)
        hi=shiftr(a,32)+shiftr(b,32)+shiftr(lo,32)
        v=ior(shiftl(iand(hi,mask),32),iand(lo,mask))
    end function

    pure elemental integer(int64) function mul64(a,b) result(v)
        integer(int64), intent(in) :: a,b
        integer(int64) :: z
        integer :: i,j
        z=0
        v=0
        do i=0,3
            do j=0,i
                z=z+ibits(a,16*j,16)*ibits(b,16*(i-j),16)
            end do
            v=ior(v,shiftl(iand(z,m16),16*i))
            z=shiftr(z,16)
        end do
    end function

    pure elemental integer(int64) function hash_mix(x) result(s)
        integer(int64), intent(in) :: x
        integer(int64), parameter :: multiplier=int(z'0E9846AF9B1A615D',int64)
        s=mul64(ieor(x,shiftr(x,32)),multiplier)
        s=mul64(ieor(s,shiftr(s,32)),multiplier)
        s=ieor(s,shiftr(s,28))
    end function

    ! MT19937 initialization and first block of tempered words. Only up to
    ! 128 are needed; then each set of four coordinates shares a group seed.
    pure subroutine mt_first_words(seed,out)
        integer(int64), intent(in) :: seed
        integer(int64), intent(out) :: out(:)
        integer(int64) :: a(0:623),t,z
        integer :: i
        a(0)=seed
        do i=1,623
            a(i)=iand(1812433253_int64*ieor(a(i-1),shiftr(a(i-1),30))+i,mask)
        end do
        do i=0,size(out)-1
            t=ior(iand(a(i),int(z'80000000',int64)),iand(a(i+1),int(z'7FFFFFFF',int64)))
            z=ieor(a(i+397),shiftr(t,1))
            if (btest(t,0)) z=ieor(z,int(z'9908B0DF',int64))
            z=ieor(z,shiftr(z,11))
            z=ieor(z,iand(shiftl(z,7),int(z'9D2C5680',int64)))
            z=ieor(z,iand(shiftl(z,15),int(z'EFC60000',int64)))
            out(i+1)=ieor(z,shiftr(z,18))
        end do
    end subroutine

    pure subroutine make_bridge(p,n,status)
        type(bridge_plan), intent(out) :: p
        integer, intent(in) :: n
        integer, intent(out) :: status
        logical, allocatable :: used(:)
        integer :: i,j,k,l
        status=qf_invalid
        if (n<1 .or. n>sobol_max_dimension) return
        p%n=n
        allocate(p%k(n),p%left(n),p%right(n),p%rw(n),p%sd(n),used(0:n-1))
        used=.false.
        used(n-1)=.true.
        p%k(1)=n
        p%left(1)=0
        p%right(1)=0
        p%rw(1)=0
        p%sd(1)=sqrt(real(n,dp))
        j=0
        do i=2,n
            do while (used(j))
                j=j+1
            end do
            k=j
            do while (.not. used(k))
                k=k+1
            end do
            l=j+(k-1-j)/2
            used(l)=.true.
            p%k(i)=l+1
            p%left(i)=j
            p%right(i)=k+1
            p%rw(i)=real(l+1-j,dp)/(k+1-j)
            p%sd(i)=sqrt(real((l+1-j)*(k-l),dp)/(k+1-j))
            j=mod(k+1,n)
        end do
        status=qf_ok
    end subroutine

    pure subroutine bridge_increments(p,z,out,status)
        type(bridge_plan), intent(in) :: p
        real(dp), intent(in) :: z(:)
        real(dp), intent(out) :: out(:)
        integer, intent(out) :: status
        real(dp) :: w(0:p%n),r
        integer :: i
        status=qf_invalid
        if (p%n==0 .or. size(z)/=p%n .or. size(out)/=p%n) return
        w(0)=0
        w(p%n)=p%sd(1)*z(1)
        do i=2,p%n
            r=p%rw(i)
            w(p%k(i))=(1-r)*w(p%left(i))+r*w(p%right(i))+p%sd(i)*z(i)
        end do
        out=w(1:)-w(:p%n-1)
        status=qf_ok
    end subroutine
end module qf_sobol_bridge
