! Fractional Adams, (3,3) Pade, lifted kernel, and Andersen-Piterbarg inversion adapted from
! QuantLib v1.44, copyright (C) 2026 Colin Alberts; licenses/quantlib-rough-heston.txt.
module qf_rough_heston
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
    use qf_equity, only: dp, black_price, qf_call, qf_put, qf_ok, qf_invalid, qf_no_convergence, qf_expired
    use qf_heston, only: heston_parameters
    implicit none
    private
    real(dp), parameter :: pi=acos(-1._dp), growth_limit=1.e40_dp
    complex(dp), parameter :: iu=(0._dp,1._dp)
    integer, parameter :: default_steps=512, max_steps=8192
    integer, parameter, public :: rough_heston_adams=0, rough_heston_pade=1, rough_heston_lifted=2
    integer, parameter :: default_factors=20, max_factors=256
    type, public :: rough_heston_parameters
        type(heston_parameters) :: variance_model
        real(dp) :: hurst
    end type
    type, public :: rough_heston_result
        real(dp) :: price
        integer :: status
    end type
    type, public :: rough_heston_diagnostics
        integer :: characteristic_evaluations=0, truncated_nodes=0
        real(dp) :: first_truncated_frequency=0._dp, magnitude_before_truncation=0._dp
        logical :: resumed_after_truncation=.false.
        integer :: method_used=rough_heston_adams, discarded_pade_evaluations=0
        integer :: lifted_factors=0, discarded_lifted_evaluations=0
        logical :: used_adams_fallback=.false.
    end type
    type :: adams_grid
        integer :: n
        real(dp) :: dt, pscale, cscale, rscale, alpha
        real(dp), allocatable :: p(:), c(:), first(:), rl(:), pade_time(:)
        real(dp), allocatable :: lc(:),ld(:),lcd(:),l0(:),l1(:),la(:)
        real(dp) :: lasum,lp,lq
    end type
    public :: rough_heston_price, rough_heston_price_strip, rough_heston_log_cf
    ! Gauss-Laguerre order 128. Weights include exp(node) for the unweighted integral.
    real(dp), parameter :: node(128) = [ &
        1.12513882636759658e-02_dp, 5.92847412690264419e-02_dp, 1.45707966594312455e-01_dp, &
        2.70553178758665080e-01_dp, 4.33841407553836822e-01_dp, 6.35597665781621912e-01_dp, &
        8.75852384546520812e-01_dp, 1.15464170197439797e+00_dp, 1.47200756316673553e+00_dp, &
        1.82799777831235022e+00_dp, 2.22266607156190243e+00_dp, 2.65607212988348129e+00_dp, &
        3.12828165502791711e+00_dp, 3.63936641985240339e+00_dp, 4.18940432959404774e+00_dp, &
        4.77847948843487647e+00_dp, 5.40668227160049941e+00_dp, 6.07410940319653658e+00_dp, &
        6.78086403997562570e+00_dp, 7.52705586122937564e+00_dp, 8.31280116500777133e+00_dp, &
        9.13822297088039193e+00_dp, 1.00034511294682229e+01_dp, 1.09086224389908821e+01_dp, &
        1.18538807690918571e+01_dp, 1.28393771922232496e+01_dp, 1.38652701228920812e+01_dp, &
        1.49317254650919278e+01_dp, 1.60389167682670788e+01_dp, 1.71870253921812655e+01_dp, &
        1.83762406810896941e+01_dp, 1.96067601476416478e+01_dp, 2.08787896669713717e+01_dp, &
        2.21925436814678356e+01_dp, 2.35482454167489195e+01_dp, 2.49461271094034878e+01_dp, &
        2.63864302471052916e+01_dp, 2.78694058217463905e+01_dp, 2.93953145962849156e+01_dp, &
        3.09644273860527548e+01_dp, 3.25770253553237481e+01_dp, 3.42334003300022403e+01_dp, &
        3.59338551273561535e+01_dp, 3.76787039037883744e+01_dp, 3.94682725217157611e+01_dp, &
        4.13028989367070878e+01_dp, 4.31829336061203790e+01_dp, 4.51087399205772286e+01_dp, &
        4.70806946597172171e+01_dp, 4.90991884737910311e+01_dp, 5.11646263927766611e+01_dp, &
        5.32774283648407732e+01_dp, 5.54380298261178908e+01_dp, 5.76468823039452261e+01_dp, &
        5.99044540558720584e+01_dp, 6.22112307469614549e+01_dp, 6.45677161681212084e+01_dp, &
        6.69744329984415572e+01_dp, 6.94319236147834289e+01_dp, 7.19407509521543744e+01_dp, &
        7.45014994187340278e+01_dp, 7.71147758697705683e+01_dp, 7.97812106449685530e+01_dp, &
        8.25014586744314471e+01_dp, 8.52762006587153536e+01_dp, 8.81061443290995072e+01_dp, &
        9.09920257947926103e+01_dp, 9.39346109844796899e+01_dp, 9.69346971903819394e+01_dp, &
        9.99931147238642666e+01_dp, 1.03110728692593995e+02_dp, 1.06288440910345443e+02_dp, &
        1.09527191951777553e+02_dp, 1.12827963365904196e+02_dp, 1.16191780063556777e+02_dp, &
        1.19619712895932011e+02_dp, 1.23112881443360195e+02_dp, 1.26672457035760189e+02_dp, &
        1.30299666028913464e+02_dp, 1.33995793363747964e+02_dp, 1.37762186439339388e+02_dp, &
        1.41600259334393030e+02_dp, 1.45511497416659580e+02_dp, 1.49497462385177698e+02_dp, &
        1.53559797796566443e+02_dp, 1.57700235133978111e+02_dp, 1.61920600485975626e+02_dp, &
        1.66222821912768865e+02_dp, 1.70608937589242231e+02_dp, 1.75081104828414595e+02_dp, &
        1.79641610105866988e+02_dp, 1.84292880225846801e+02_dp, 1.89037494793954096e+02_dp, &
        1.93878200190472967e+02_dp, 1.98817925273720618e+02_dp, 2.03859799085769851e+02_dp, &
        2.09007170885510874e+02_dp, 2.14263632898788018e+02_dp, 2.19633046255578165e+02_dp, &
        2.25119570684209037e+02_dp, 2.30727698658203622e+02_dp, 2.36462294850177670e+02_dp, &
        2.42328641949702700e+02_dp, 2.48332494162357193e+02_dp, 2.54480140044869131e+02_dp, &
        2.60778476773579769e+02_dp, 2.67235098528953813e+02_dp, 2.73858402462693618e+02_dp, &
        2.80657716776323468e+02_dp, 2.87643456899219359e+02_dp, 2.94827317787647758e+02_dp, &
        3.02222513246449466e+02_dp, 3.09844077326612648e+02_dp, 3.17709248954906286e+02_dp, &
        3.25837970121194928e+02_dp, 3.34253542067654109e+02_dp, 3.42983506273825299e+02_dp, &
        3.52060853546526175e+02_dp, 3.61525726392325055e+02_dp, 3.71427889214327536e+02_dp, &
        3.81830444119061099e+02_dp, 3.92815671240808115e+02_dp, 4.04494724750515104e+02_dp, &
        4.17024902977989029e+02_dp, 4.30643444166597362e+02_dp, 4.45743096973928004e+02_dp, &
        4.63080034109446274e+02_dp, 4.84615543986443981e+02_dp ]
    real(dp), parameter :: weight(128) = [ &
        2.88749063802823634e-02_dp, 6.72194735901174845e-02_dp, 1.05630858609865846e-01_dp, &
        1.44062972718091459e-01_dp, 1.82517638970729756e-01_dp, 2.20999945699242695e-01_dp, &
        2.59515513411555154e-01_dp, 2.98070111382724323e-01_dp, 3.36669578569557759e-01_dp, &
        3.75319804938759494e-01_dp, 4.14026728524874210e-01_dp, 4.52796337472652299e-01_dp, &
        4.91634673938640132e-01_dp, 5.30547838807674088e-01_dp, 5.69541996838130005e-01_dp, &
        6.08623382084326314e-01_dp, 6.47798303535560449e-01_dp, 6.87073150950922251e-01_dp, &
        7.26454400886065721e-01_dp, 7.65948622917648758e-01_dp, 8.05562486075818041e-01_dp, &
        8.45302765497781494e-01_dp, 8.85176349318088529e-01_dp, 9.25190245812142043e-01_dp, &
        9.65351590811841631e-01_dp, 1.00566765541243508e+00_dp, 1.04614585399233606e+00_dp, &
        1.08679375256790922e+00_dp, 1.12761907750786583e+00_dp, 1.16862972463244752e+00_dp, &
        1.20983376872564286e+00_dp, 1.25123947348911480e+00_dp, 1.29285530197030285e+00_dp, &
        1.33468992749802196e+00_dp, 1.37675224516195382e+00_dp, 1.41905138387560847e+00_dp, &
        1.46159671906437949e+00_dp, 1.50439788602432922e+00_dp, 1.54746479400063586e+00_dp, &
        1.59080764103809957e+00_dp, 1.63443692966142473e+00_dp, 1.67836348344656483e+00_dp, &
        1.72259846454980647e+00_dp, 1.76715339226808443e+00_dp, 1.81204016270740631e+00_dp, &
        1.85727106964712951e+00_dp, 1.90285882669086015e+00_dp, 1.94881659080688818e+00_dp, &
        1.99515798736727201e+00_dp, 2.04189713680705243e+00_dp, 2.08904868303417013e+00_dp, &
        2.13662782373482196e+00_dp, 2.18465034273149827e+00_dp, 2.23313264456620253e+00_dp, &
        2.28209179149958619e+00_dp, 2.33154554313265638e+00_dp, 2.38151239888396349e+00_dp, &
        2.43201164356998278e+00_dp, 2.48306339637461093e+00_dp, 2.53468866350983468e+00_dp, &
        2.58690939491304617e+00_dp, 2.63974854535832426e+00_dp, 2.69323014040186104e+00_dp, &
        2.74737934762813119e+00_dp, 2.80222255371721962e+00_dp, 2.85778744791288064e+00_dp, &
        2.91410311254125043e+00_dp, 2.97120012130024058e+00_dp, 3.02911064613903580e+00_dp, &
        3.08786857363629830e+00_dp, 3.14750963190525423e+00_dp, 3.20807152918587679e+00_dp, &
        3.26959410543004036e+00_dp, 3.33211949836484322e+00_dp, 3.39569232571136226e+00_dp, &
        3.46035988547729501e+00_dp, 3.52617237649240733e+00_dp, 3.59318314168953457e+00_dp, &
        3.66144893697152352e+00_dp, 3.73103022894629399e+00_dp, 3.80199152530363316e+00_dp, &
        3.87440174217932132e+00_dp, 3.94833461356086435e+00_dp, 4.02386914858900280e+00_dp, &
        4.10109014358269253e+00_dp, 4.18008875677629188e+00_dp, 4.26096315511589907e+00_dp, &
        4.34381924417876153e+00_dp, 4.42877149419651772e+00_dp, 4.51594387770004779e+00_dp, &
        4.60547093716065703e+00_dp, 4.69749900471911452e+00_dp, 4.79218760046398629e+00_dp, &
        4.88971104130019008e+00_dp, 4.99026029924643222e+00_dp, 5.09404515661054624e+00_dp, &
        5.20129671623844203e+00_dp, 5.31227033871696275e+00_dp, 5.42724909582172277e+00_dp, &
        5.54654785195728639e+00_dp, 5.67051811427802921e+00_dp, 5.79955383018046966e+00_dp, &
        5.93409836081788189e+00_dp, 6.07465292578356575e+00_dp, 6.22178690370119192e+00_dp, &
        6.37615049497625641e+00_dp, 6.53849042045300699e+00_dp, 6.70966956309267459e+00_dp, &
        6.89069178955204986e+00_dp, 7.08273366201890742e+00_dp, 7.28718544155936598e+00_dp, &
        7.50570481104999931e+00_dp, 7.74028830334253470e+00_dp, 7.99336783548551111e+00_dp, &
        8.26794359099111809e+00_dp, 8.56777077298150047e+00_dp, 8.89762835422829390e+00_dp, &
        9.26371650687915604e+00_dp, 9.67426325971302603e+00_dp, 1.01404858100874424e+01_dp, &
        1.06781835924398987e+01_dp, 1.13105266426896023e+01_dp, 1.20732814589392401e+01_dp, &
        1.30255082457758355e+01_dp, 1.42742179080519076e+01_dp, 1.60417337423997459e+01_dp, &
        1.89065512505423925e+01_dp, 2.52580652575145130e+01_dp ]
contains
    pure elemental logical function valid(model)
        type(rough_heston_parameters), intent(in) :: model
        type(heston_parameters) :: p
        p=model%variance_model
        valid=.false.
        if (.not.all(ieee_is_finite([p%v0,p%kappa,p%theta,p%sigma,p%rho,model%hurst]))) return
        valid=min(p%v0,p%kappa,p%theta,p%sigma)>=0 .and. max(p%v0,p%kappa,p%theta,p%sigma)<=1.e4_dp .and. &
            abs(p%rho)<=1 .and. model%hurst>0 .and. model%hurst<=.5_dp
    end function

    pure subroutine make_grid(a,t,n,g,method,factors)
        real(dp), intent(in) :: a,t
        integer, intent(in) :: n,method,factors
        type(adams_grid), intent(out) :: g
        real(dp) :: ap(0:n+1), ap1(0:n+1), rp(0:n), b
        integer :: k
        g%n=n
        g%alpha=a
        g%dt=t/n
        if (method==rough_heston_lifted) then
            call make_lift_grid(g,t,factors)
            return
        end if
        b=1-a
        g%pscale=g%dt**a/gamma(a+1)
        g%cscale=g%dt**a/gamma(a+2)
        g%rscale=g%dt**b/gamma(b+2)
        allocate(g%rl(1:n-1))
        if (method==rough_heston_pade) then
            allocate(g%pade_time(n))
            do k=1,n
                g%pade_time(k)=(k*g%dt)**a
            end do
        else
            allocate(g%p(0:n-1),g%c(0:n-1),g%first(0:n-1))
            do k=0,n+1
                ap(k)=real(k,dp)**a
                ap1(k)=ap(k)*k
            end do
            do k=0,n-1
                g%p(k)=ap(k+1)-ap(k)
                g%c(k)=ap1(k+2)+ap1(k)-2*ap1(k+1)
                g%first(k)=ap1(k)-(k-a)*ap(k+1)
            end do
        end if
        g%rl=0
        if (b>0) then
            do k=0,n
                rp(k)=real(k,dp)**(b+1)
            end do
            do k=1,n-1
                g%rl(k)=rp(k+1)+rp(k-1)-2*rp(k)
            end do
        end if
        ! The initial solution is zero; both integrals omit its zero contribution.
    end subroutine

    pure subroutine solve_cf(z,p,g,lnphi,ok)
        complex(dp), intent(in) :: z
        type(heston_parameters), intent(in) :: p
        type(adams_grid), intent(in) :: g
        complex(dp), intent(out) :: lnphi
        logical, intent(out) :: ok
        complex(dp) :: rhs(0:g%n-1), c0,c1,h,pred,ps,cs,ordinary,fractional
        real(dp) :: c2
        integer :: k,j
        ok=.false.
        lnphi=cmplx(0._dp,0._dp,dp)
        c0=-.5_dp*z*(z+iu)
        c1=iu*(p%rho*p%sigma)*z-p%kappa
        c2=.5_dp*p%sigma**2
        rhs(0)=c0
        ordinary=0
        fractional=0
        do k=0,g%n-1
            ps=g%p(k)*c0
            cs=g%first(k)*c0
            do j=1,k
                ps=ps+g%p(k-j)*rhs(j)
                cs=cs+g%c(k-j)*rhs(j)
            end do
            pred=g%pscale*ps
            if (abs(pred)>growth_limit) return
            h=g%cscale*(cs+c0+(c1+c2*pred)*pred)
            if (abs(h)>growth_limit) return
            if (k+1<g%n) then
                rhs(k+1)=c0+(c1+c2*h)*h
                ordinary=ordinary+h
                fractional=fractional+g%rl(g%n-k-1)*h
            end if
        end do
        lnphi=p%kappa*p%theta*g%dt*(ordinary+.5_dp*h)+p%v0*g%rscale*(fractional+h)
        ok=ieee_is_finite(real(lnphi,dp)).and.ieee_is_finite(aimag(lnphi))
    end subroutine

    pure elemental real(dp) function rgamma(x)
        real(dp), intent(in) :: x
        rgamma=0
        if (x/=0 .and. x/=-1) rgamma=1/gamma(x)
    end function

    pure complex(dp) function det3(m) result(d)
        complex(dp), intent(in) :: m(3,3)
        d=m(1,1)*(m(2,2)*m(3,3)-m(2,3)*m(3,2)) &
         -m(1,2)*(m(2,1)*m(3,3)-m(2,3)*m(3,1)) &
         +m(1,3)*(m(2,1)*m(3,2)-m(2,2)*m(3,1))
    end function

    ! Gatheral–Radoicic (3,3) Padé matching, as implemented in QuantLib v1.44.
    pure subroutine solve_pade_cf(z,p,g,lnphi,ok)
        complex(dp), intent(in) :: z
        type(heston_parameters), intent(in) :: p
        type(adams_grid), intent(in) :: g
        complex(dp), intent(out) :: lnphi
        logical, intent(out) :: ok
        complex(dp) :: c0,c1,b(3),w,a_root,lg(0:2),mat(3,3),tmp(3,3),d,q(3),num(3)
        complex(dp) :: h,den,ordinary,fractional
        real(dp) :: a,s,c2,y,y2,y3
        integer :: j
        lnphi=0
        ok=.false.
        a=g%alpha
        c0=-.5_dp*z*(z+iu)
        if (abs(c0)<1.e-14_dp) then
            ok=.true.
            return
        end if
        s=p%sigma
        if (s<1.e-8_dp) return
        c1=iu*(p%rho*s)*z-p%kappa
        c2=.5_dp*s*s
        b(1)=c0*rgamma(1+a)
        b(2)=c1*b(1)*gamma(1+a)*rgamma(1+2*a)
        b(3)=(c1*b(2)+c2*b(1)*b(1))*gamma(1+2*a)*rgamma(1+3*a)
        b=b/[s,s*s,s*s*s]
        w=p%kappa/s-iu*(p%rho*z)
        a_root=sqrt(z*(z+iu)+w*w)
        if (abs(a_root)<=1.e-8_dp) return
        lg(0)=(w-a_root)/s
        lg(1)=-lg(0)*rgamma(1-a)/a_root
        lg(2)=lg(0)*rgamma(1-2*a)/(a_root*a_root)+.5_dp*s*lg(1)*lg(1)/a_root
        mat(:,1)=[lg(0),-b(1),-b(2)]
        mat(:,2)=[lg(1),lg(0),-b(1)]
        mat(:,3)=[lg(2),lg(1),lg(0)]
        d=det3(mat)
        if (abs(d)<=1.e-12_dp) return
        do j=1,3
            tmp=mat
            tmp(:,j)=b
            q(j)=det3(tmp)/d
        end do
        num=[b(1),b(2)+b(1)*q(1),b(3)+b(2)*q(1)+b(1)*q(2)]
        ordinary=0
        fractional=0
        do j=1,g%n
            y=s*g%pade_time(j)
            y2=y*y
            y3=y2*y
            den=1+y*(q(1)+y*(q(2)+y*q(3)))
            ! Reject a sampled near pole, rather than folding its value into the Fourier integral.
            if (abs(den)<=1.e-11_dp*(1+y*abs(q(1))+y2*abs(q(2))+y3*abs(q(3)))) return
            h=y*(num(1)+y*(num(2)+y*num(3)))/den
            if (abs(h)>growth_limit) return
            if (j<g%n) then
                ordinary=ordinary+h
                fractional=fractional+g%rl(g%n-j)*h
            end if
        end do
        lnphi=p%kappa*p%theta*g%dt*(ordinary+.5_dp*h)+p%v0*g%rscale*(fractional+h)
        ok=ieee_is_finite(real(lnphi,dp)).and.ieee_is_finite(aimag(lnphi))
        if (.not.ok) lnphi=0
    end subroutine

    pure elemental real(dp) function expm1_ratio(y) result(p)
        real(dp), intent(in) :: y
        if (abs(y)<1.e-3_dp) then
            p=1+y*(.5_dp+y*(1._dp/6+y*(1._dp/24+y*(1._dp/120+y/720))))
        else
            p=(exp(y)-1)/y
        end if
    end function

    pure subroutine lift_phi(x,p)
        real(dp), intent(in) :: x
        real(dp), intent(out) :: p(3)
        real(dp) :: term,xx
        integer :: j,k
        if (x<1) then
            do j=1,3
                term=1/gamma(real(j+1,dp))
                p(j)=term
                do k=1,24
                    term=-term*x/(k+j)
                    p(j)=p(j)+term
                    if (abs(term)<=1.e-18_dp*abs(p(j))) exit
                end do
            end do
        else
            xx=exp(-x)-1
            p=[-xx/x,(x+xx)/x**2,(.5_dp*x*x-x-xx)/x**3]
        end if
    end subroutine

    ! Bernstein measure interval masses and barycentres of QuantLib's
    ! fractional kernel, with the rates constructed in units of 1/T.
    pure subroutine make_lift_grid(g,t,nf)
        type(adams_grid), intent(inout) :: g
        real(dp), intent(in) :: t
        integer, intent(in) :: nf
        real(dp) :: a,b,norm,lo,hi,eta,dlog,ratio,w0,r0,weight,x,phi(3),scale
        integer :: i,n
        a=g%alpha
        b=1-a
        n=merge(1,nf,b==0)
        allocate(g%lc(n),g%ld(n),g%lcd(n),g%l0(n),g%l1(n),g%la(n))
        lo=1/sqrt(real(n,dp))
        hi=4*real(n,dp)**2.5_dp
        norm=1
        if (b>1.e-9_dp) norm=sin(pi*b)/(pi*b)
        scale=norm*t**(-b)
        eta=merge(hi,lo,n==1)
        ratio=1; w0=0; r0=0
        if (n>1) then
            dlog=log(hi/lo)/(n-1)
            ratio=exp(dlog)
            w0=scale*(b*dlog)*expm1_ratio(b*dlog)
            r0=expm1_ratio((1+b)*dlog)/expm1_ratio(b*dlog)
        end if
        g%lp=0; g%lq=0
        do i=1,n
            if (i==1) then
                weight=scale*eta**b
                x=b*eta/(1+b)
            else
                weight=w0*eta**b
                x=r0*eta
                eta=eta*ratio
            end if
            x=x/g%n
            call lift_phi(x,phi)
            g%lc(i)=weight
            g%ld(i)=exp(-x)
            g%lcd(i)=weight*g%ld(i)
            g%l0(i)=g%dt*(phi(1)-phi(2))
            g%l1(i)=g%dt*phi(2)
            g%la(i)=weight*g%dt*phi(1)
            g%lp=g%lp+weight*g%dt**2*phi(2)
            g%lq=g%lq+weight*g%dt**2*phi(3)
        end do
        g%lasum=sum(g%la)
    end subroutine

    pure subroutine solve_lift_cf(z,p,g,lnphi,ok)
        complex(dp), intent(in) :: z
        type(heston_parameters), intent(in) :: p
        type(adams_grid), intent(in) :: g
        complex(dp), intent(out) :: lnphi
        logical, intent(out) :: ok
        complex(dp) :: state(size(g%lc)),c0,c1,fn,fp,ff,pred,next,step_int,int_f,int_psi
        real(dp) :: c2
        integer :: i,k
        lnphi=0
        ok=.false.
        c0=-.5_dp*z*(z+iu)
        c1=iu*(p%rho*p%sigma)*z-p%kappa
        c2=.5_dp*p%sigma**2
        fn=c0
        state=0
        int_f=0; int_psi=0
        do k=1,g%n
            pred=g%lasum*fn
            do i=1,size(state)
                pred=pred+g%lcd(i)*state(i)
            end do
            if (abs(pred)>growth_limit) return
            fp=c0+(c1+c2*pred)*pred
            next=0; step_int=0
            do i=1,size(state)
                step_int=step_int+g%la(i)*state(i)
                state(i)=g%ld(i)*state(i)+g%l0(i)*fn+g%l1(i)*fp
                next=next+g%lc(i)*state(i)
            end do
            if (abs(next)>growth_limit) return
            ff=c0+(c1+c2*next)*next
            int_f=int_f+.5_dp*g%dt*(fn+ff)
            int_psi=int_psi+step_int+g%lp*fn+g%lq*(ff-fn)
            fn=ff
        end do
        lnphi=p%v0*int_f+p%kappa*p%theta*int_psi
        ok=ieee_is_finite(real(lnphi,dp)).and.ieee_is_finite(aimag(lnphi))
        if (.not.ok) lnphi=0
    end subroutine

    pure subroutine solve_method(z,p,g,method,lnphi,ok)
        complex(dp), intent(in) :: z
        type(heston_parameters), intent(in) :: p
        type(adams_grid), intent(in) :: g
        integer, intent(in) :: method
        complex(dp), intent(out) :: lnphi
        logical, intent(out) :: ok
        if (method==rough_heston_pade) then
            call solve_pade_cf(z,p,g,lnphi,ok)
        else if (method==rough_heston_lifted) then
            call solve_lift_cf(z,p,g,lnphi,ok)
        else
            call solve_cf(z,p,g,lnphi,ok)
        end if
    end subroutine

    pure elemental function rough_heston_log_cf(z,maturity,model,time_steps,method,factors) result(lnphi)
        complex(dp), intent(in) :: z
        real(dp), intent(in) :: maturity
        type(rough_heston_parameters), intent(in) :: model
        integer, intent(in), optional :: time_steps, method, factors
        complex(dp) :: lnphi
        type(adams_grid) :: g
        logical :: ok
        integer :: n,m,nf
        real(dp) :: nan
        ! Failure returns complex NaN; no output status argument in the elemental API.
        nan=ieee_value(0._dp,ieee_quiet_nan)
        lnphi=cmplx(nan,nan,dp)
        n=default_steps
        if (present(time_steps)) n=time_steps
        m=rough_heston_adams
        if (present(method)) m=method
        if (m<rough_heston_adams.or.m>rough_heston_lifted) return
        nf=default_factors
        if (present(factors)) nf=factors
        if (nf<1.or.nf>max_factors) return
        if (.not.valid(model).or.n<1.or.n>max_steps) return
        if (.not.all(ieee_is_finite([real(z,dp),aimag(z),maturity]))) return
        if (maturity<0.or.maturity>100.or.abs(z)>1.e5_dp) return
        if (maturity==0) then
            lnphi=0
            return
        end if
        call make_grid(model%hurst+.5_dp,maturity,n,g,m,nf)
        call solve_method(z,model%variance_model,g,m,lnphi,ok)
        if (.not.ok) lnphi=cmplx(nan,nan,dp)
    end function

    pure elemental function rough_heston_price(side,spot,strike,maturity,rate,dividend_yield,model, &
                                               time_steps,method,adams_fallback,factors) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(rough_heston_parameters), intent(in) :: model
        integer, intent(in), optional :: time_steps, method, factors
        logical, intent(in), optional :: adams_fallback
        type(rough_heston_result) :: out, strip(1)
        type(rough_heston_diagnostics) :: diag
        call rough_heston_price_strip([side],spot,[strike],maturity,rate,dividend_yield,model,strip,diag, &
                                    time_steps,method,adams_fallback,factors)
        out=strip(1)
    end function

    pure subroutine rough_heston_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out,diag, &
                                             time_steps,method,adams_fallback,factors)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(rough_heston_parameters), intent(in) :: model
        type(rough_heston_result), intent(out) :: out(:)
        type(rough_heston_diagnostics), intent(out) :: diag
        integer, intent(in), optional :: time_steps, method, factors
        logical, intent(in), optional :: adams_fallback
        integer :: m,discarded,nf
        logical :: retry
        m=rough_heston_adams
        if (present(method)) m=method
        retry=.true.
        if (present(adams_fallback)) retry=adams_fallback
        nf=default_factors
        if (present(factors)) nf=factors
        call price_strip_core(side,spot,strike,maturity,rate,dividend_yield,model,out,diag,m,nf,time_steps)
        if (m/=rough_heston_adams.and.retry.and.any(out%status==qf_no_convergence)) then
            discarded=diag%characteristic_evaluations
            call price_strip_core(side,spot,strike,maturity,rate,dividend_yield,model,out,diag, &
                                  rough_heston_adams,nf,time_steps)
            diag%used_adams_fallback=.true.
            if (m==rough_heston_pade) diag%discarded_pade_evaluations=discarded
            if (m==rough_heston_lifted) diag%discarded_lifted_evaluations=discarded
            diag%characteristic_evaluations=diag%characteristic_evaluations+discarded
        end if
    end subroutine

    pure subroutine price_strip_core(side,spot,strike,maturity,rate,dividend_yield,model,out,diag,method,factors,time_steps)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(rough_heston_parameters), intent(in) :: model
        type(rough_heston_result), intent(out) :: out(:)
        type(rough_heston_diagnostics), intent(out) :: diag
        integer, intent(in), optional :: time_steps
        integer, intent(in) :: method,factors
        type(adams_grid) :: g
        complex(dp) :: z, lp, cf, bs, kernel(size(node))
        real(dp) :: w2, fwd, df, freq, scale, timev, lower, upper, val, prev, nan
        logical :: ok
        integer :: n,i,j
        diag=rough_heston_diagnostics()
        diag%method_used=method
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=rough_heston_result(nan,qf_invalid)
        if (size(side)/=size(strike).or.size(out)/=size(side).or.size(out)==0) return
        if (method<rough_heston_adams.or.method>rough_heston_lifted) return
        if (factors<1.or.factors>max_factors) return
        if (.not.valid(model)) return
        n=default_steps
        if (present(time_steps)) n=time_steps
        if (n<1.or.n>max_steps) return
        if (.not.all(ieee_is_finite([spot,maturity,rate,dividend_yield]))) return
        if (spot<1.e-50_dp.or.spot>1.e50_dp.or.maturity<0.or.maturity>100) return
        if (max(abs(rate),abs(dividend_yield))>100._dp) return
        if (max(abs(rate),abs(dividend_yield),abs(rate-dividend_yield))*maturity>50) return
        fwd=spot*exp((rate-dividend_yield)*maturity)
        df=exp(-rate*maturity)
        if (maturity>0) then
            do j=1,size(out)
                if (side(j)/=qf_call.and.side(j)/=qf_put) cycle
                if (.not.ieee_is_finite(strike(j))) cycle
                if (strike(j)>=1.e-50_dp.and.strike(j)<=1.e50_dp) out(j)%status=qf_no_convergence
            end do
            if (.not.any(out%status==qf_no_convergence)) return
            call make_grid(model%hurst+.5_dp,maturity,n,g,method,factors)
            if (method==rough_heston_lifted) diag%lifted_factors=size(g%lc)
            call solve_method(-.5_dp*iu,model%variance_model,g,method,lp,ok)
            diag%characteristic_evaluations=1
            if (.not.ok.or.real(lp,dp)>0) return
            w2=-8*real(lp,dp)
            if (w2>1024) return
            prev=1
            do i=1,size(node)
                z=cmplx(node(i),-.5_dp,dp)
                call solve_method(z,model%variance_model,g,method,lp,ok)
                diag%characteristic_evaluations=diag%characteristic_evaluations+1
                bs=exp(-.5_dp*w2*(node(i)**2+.25_dp))
                cf=0
                if (ok.and.real(lp,dp)<=0) then
                    cf=exp(lp)
                    if (diag%truncated_nodes>0) diag%resumed_after_truncation=.true.
                    prev=abs(cf)
                else
                    if (method==rough_heston_pade) return
                    if (diag%truncated_nodes==0) then
                        diag%first_truncated_frequency=node(i)
                        diag%magnitude_before_truncation=prev
                    end if
                    diag%truncated_nodes=diag%truncated_nodes+1
                end if
                kernel(i)=weight(i)*(bs-cf)/(node(i)**2+.25_dp)
            end do
            if (diag%truncated_nodes==size(node)) return
        end if
        do j=1,size(out)
            out(j)%status=qf_invalid
            if (side(j)/=qf_call.and.side(j)/=qf_put) cycle
            if (.not.ieee_is_finite(strike(j))) cycle
            if (strike(j)<1.e-50_dp.or.strike(j)>1.e50_dp) cycle
            lower=df*max(side(j)*(fwd-strike(j)),0._dp)
            if (maturity==0) then
                out(j)=rough_heston_result(lower,qf_expired)
                cycle
            end if
            freq=log(fwd/strike(j))
            scale=df*sqrt(fwd)*sqrt(strike(j))/pi
            timev=black_price(merge(qf_put,qf_call,fwd>=strike(j)),fwd,strike(j),df,sqrt(w2))
            val=0
            do i=1,size(node)
                val=val+real(exp(iu*node(i)*freq)*kernel(i),dp)
            end do
            val=lower+timev+scale*val
            upper=df*merge(fwd,strike(j),side(j)==qf_call)
            ! Never report large numerical arbitrage violations as usable prices.
            if (val<lower-1.e-9_dp*upper.or.val>upper+1.e-9_dp*upper) then
                out(j)%status=qf_no_convergence
            else
                out(j)=rough_heston_result(max(lower,min(upper,val)),qf_ok)
            end if
        end do
    end subroutine
end module qf_rough_heston
