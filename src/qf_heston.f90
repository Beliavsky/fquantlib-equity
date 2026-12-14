! Gatheral Fourier inversion and stable log characteristic function adapted from
! QuantLib v1.41, ql/pricingengines/vanilla/analytichestonengine.cpp (see licenses/quantlib-heston.txt).
! Copyright (C) 2004, 2005, 2008 Klaus Spanderen; Copyright (C) 2007 StatPro Italia srl
module qf_heston
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_quiet_nan, ieee_value
    use qf_equity, only: dp, qf_call, qf_put, qf_ok, qf_invalid, qf_no_convergence, qf_expired, black_price
    use qf_bsm_hull_white, only: kernel_moments
    use qf_heston_efgl_table, only: efgl_omega,efgl_table
    implicit none
    private
    real(dp), parameter :: pi = acos(-1.0_dp)
    integer, parameter :: panel_cap = 8191

    type, public :: heston_parameters
        real(dp) :: v0, kappa, theta, sigma, rho
    end type heston_parameters

    type, public :: heston_result
        real(dp) :: price, estimated_error
        integer :: status, evaluations
    end type heston_result

    type, public :: bates_jumps
        real(dp) :: intensity, log_mean, log_stddev
    end type bates_jumps
    type(bates_jumps), parameter :: no_jump = bates_jumps(0.0_dp,0.0_dp,0.0_dp)
    type, public :: bates_double_exp_jumps
        real(dp) :: intensity, up_mean, down_mean, up_probability
    end type bates_double_exp_jumps
    public :: bates_double_exp_price, bates_double_exp_price_strip
    ! Both correlations with the short-rate Brownian motion are zero.
    type, public :: heston_hw_rate_parameters
        real(dp) :: mean_reversion, rate_vol
    end type heston_hw_rate_parameters
    public :: hw_deterministic_covariance
    public :: heston_hw_price, heston_hw_price_strip, h1_hw_price, h1_hw_price_strip
    public :: heston_price, heston_price_strip, bates_price, bates_price_strip

    ! Heston terminal law, with explicit log-spot and spot units.
    type, public :: heston_terminal_result
        real(dp) :: cdf,log_density,spot_density,cdf_error,log_density_error
        logical :: atom
        integer :: status,evaluations
    end type
    type, public :: heston_quantile_result
        real(dp) :: log_spot,spot,probability_error
        logical :: atom
        integer :: status,evaluations
    end type
    public :: heston_terminal_law,heston_terminal_quantile
    public :: heston_cos_price,heston_cos_price_strip
    public :: heston_tail_price,heston_tail_price_strip
    public :: heston_efgl_price,heston_efgl_price_strip
    public :: heston_angled_price,heston_angled_price_strip,heston_angled_select

    real(dp), parameter :: x8(4) = [ &
        0.18343464249564978_dp, 0.52553240991632899_dp, &
        0.79666647741362673_dp, 0.96028985649753618_dp ]
    real(dp), parameter :: w8(4) = [ &
        0.36268378337836166_dp, 0.31370664587788688_dp, &
        0.22238103445337443_dp, 0.10122853629037706_dp ]
    real(dp), parameter :: x16(8) = [ &
        0.095012509837637441_dp, 0.28160355077925892_dp, &
        0.45801677765722737_dp, 0.61787624440264377_dp, &
        0.755404408355003_dp, 0.86563120238783176_dp, &
        0.9445750230732326_dp, 0.98940093499164994_dp ]
    real(dp), parameter :: w16(8) = [ &
        0.18945061045506864_dp, 0.18260341504492364_dp, &
        0.16915651939500265_dp, 0.14959598881657671_dp, &
        0.12462897125553407_dp, 0.095158511682492605_dp, &
        0.062253523938647456_dp, 0.027152459411754176_dp ]
    ! Gauss-Laguerre nodes; weights include exp(node) for an unweighted integral.
    real(dp), parameter :: glx64(64) = [ &
        0.022415874146705279_dp, 0.11812251209677049_dp, 0.2903657440180365_dp, &
        0.53928622122797898_dp, 0.86503700464811395_dp, 1.2678140407752414_dp, &
        1.7478596260594363_dp, 2.3054637393075086_dp, 2.9409651567252517_dp, &
        3.6547526502072905_dp, 4.4472663433130943_dp, 5.31899925449639_dp, &
        6.2704990469236543_dp, 7.3023700025873959_dp, 8.4152752394830248_dp, &
        9.6099391927961086_dp, 10.887150383886372_dp, 12.247764504244302_dp, &
        13.692707845547506_dp, 15.22298111152473_dp, 16.839663652648738_dp, &
        18.54391817085919_dp, 20.336995948730234_dp, 22.220242665950877_dp, &
        24.195104875933254_dp, 26.263137227118484_dp, 28.426010527501028_dp, &
        30.685520767525972_dp, 33.043599236437828_dp, 35.502323891141209_dp, &
        38.06393216564647_dp, 40.730835444458627_dp, 43.505635466421531_dp, &
        46.391142978616195_dp, 49.390399025624689_dp, 52.506699341346298_dp, &
        55.743622413278381_dp, 59.10506191901711_dp, 62.595264400151393_dp, &
        66.218873251247558_dp, 69.980980377146821_dp, 73.887187232482958_dp, &
        77.943677434463126_dp, 82.157303778319303_dp, 86.535693349456523_dp, &
        91.087375613133091_dp, 95.821940015520724_dp, 100.75023196951398_dp, &
        105.88459946879995_dp, 111.23920752443958_dp, 116.8304450513065_dp, &
        122.67746026853858_dp, 128.80287876923768_dp, 135.23378794952583_dp, &
        142.00312148993152_dp, 149.15166590004938_dp, 156.73107513267115_dp, &
        164.80860265515051_dp, 173.47494683642427_dp, 182.85820469143147_dp, &
        193.15113603707292_dp, 204.67202848505946_dp, 218.03185193532852_dp, &
        234.80957917132616_dp ]
    real(dp), parameter :: glw64(64) = [ &
        0.057528037889450899_dp, 0.13394745001254643_dp, 0.2105595201900621_dp, &
        0.28730674159313568_dp, 0.3642274436366707_dp, 0.44136699150996372_dp, &
        0.51877249074439347_dp, 0.59649217861688986_dp, 0.67457542899596623_dp, &
        0.75307288621771307_dp, 0.8320366406138453_dp, 0.91152042608957951_dp, &
        0.99157983552705375_dp, 1.0722725541696463_dp, 1.1536586127339672_dp, &
        1.2358006627934297_dp, 1.3187642775526562_dp, 1.4026182816757395_dp, &
        1.4874351144192364_dp, 1.5732912309977114_dp, 1.6602675479032516_dp, &
        1.7484499388446968_dp, 1.8379297891025952_dp, 1.9288046174524807_dp, &
        2.0211787764499864_dp, 2.1151642438579885_dp, 2.2108815204188628_dp, &
        2.30846065213612_dp, 2.4080423988763182_dp, 2.5097795756063328_dp, &
        2.6138385981803709_dp, 2.7204012725974698_dp, 2.8296668754583907_dp, &
        2.941854584510768_dp, 3.0572063324036414_dp, 3.1759901750556923_dp, &
        3.2985042897178198_dp, 3.4250817487301894_dp, 3.5560962557132045_dp, &
        3.6919690851150202_dp, 3.8331775388916793_dp, 3.9802653330613751_dp, &
        4.133855463009481_dp, 4.2946662860684581_dp, 4.4635318277969036_dp, &
        4.6414277027022903_dp, 4.8295046006494005_dp, 5.0291321227987789_dp, &
        5.2419570128765161_dp, 5.4699817855498631_dp, 5.7156728619183816_dp, &
        5.9821124019166723_dp, 6.27321659221733_dp, 6.5940581356178782_dp, &
        6.9513580176962133_dp, 7.3542639486075103_dp, 7.8156389859660802_dp, &
        8.3543144845330293_dp, 8.9993075322542815_dp, 9.7984432991097421_dp, &
        10.838203459057304_dp, 12.297875504358377_dp, 14.642878496845302_dp, &
        19.790473041732078_dp ]
    real(dp), parameter :: glx96(96) = [ &
        0.014982473862797354_dp, 0.07894612304880208_dp, 0.19403943619415143_dp, &
        0.36031849940301375_dp, 0.5778305997114499_dp, 0.84663433340836913_dp, &
        1.1668015752788021_dp, 1.538417935202955_dp, 1.9615829778382894_dp, &
        2.4364104013990189_dp, 2.9630282193904725_dp, 3.5415789580835457_dp, &
        4.1722198744791781_dp, 4.855123197087293_dp, 5.590476391052805_dp, &
        6.3784824489169116_dp, 7.2193602082647388_dp, 8.113344697561967_dp, &
        9.0606875115786671_dp, 10.061657217920365_dp, 11.116539796327313_dp, &
        12.225639112560643_dp, 13.389277428867983_dp, 14.607795953212266_dp, &
        15.881555429656906_dp, 17.210936772530591_dp, 18.596341747247472_dp, &
        20.038193700936485_dp, 21.536938346340012_dp, 23.093044602780189_dp, &
        24.707005498365575_dp, 26.379339138025454_dp, 28.110589742419663_dp, &
        29.90132876328396_dp, 31.752156081341955_dp, 33.663701293552073_dp, &
        35.63662509717134_dp, 37.671620778917152_dp, 39.769415818406571_dp, &
        41.930773616063341_dp, 44.156495356822944_dp, 46.447422022255019_dp, &
        48.80443656518198_dp, 51.22846626253061_dp, 53.720485264039453_dp, &
        56.2815173565969_dp, 58.91263896644579_dp, 61.614982424312103_dp, &
        64.389739521759253_dp, 67.238165390809257_dp, 70.161582743195794_dp, &
        73.16138651062802_dp, 76.239048933276436_dp, 79.39612515049825_dp, &
        82.634259355789894_dp, 85.955191587319689_dp, 89.360765236439903_dp, &
        92.852935369656137_dp, 96.433777975079863_dp, 100.10550026295192_dp, &
        103.87045217208401_dp, 107.73113926088293_dp, 111.69023719409228_dp, &
        115.75060807590457_dp, 119.915318928456_dp, 124.18766267424257_dp, &
        128.57118205471409_dp, 133.06969700919888_dp, 137.68733615365946_dp, &
        142.42857314463936_dp, 147.29826889966063_dp, 152.30172088426704_dp, &
        157.44472098579493_dp, 162.73362389978385_dp, 168.17542849200794_dp, &
        173.77787531794405_dp, 179.54956445549479_dp, 185.50009914428216_dp, &
        191.64026258848975_dp, 197.98223791899625_dp, 204.53988511337843_dp, &
        211.329094261168_dp, 218.36824295658658_dp, 225.67879852346945_dp, &
        233.28612622783123_dp, 241.22059803677632_dp, 249.51915306252911_dp, &
        258.22756081641927_dp, 267.4038241570986_dp, 277.12352531608184_dp, &
        287.48869682640986_dp, 298.64361369930469_dp, 310.80567968618624_dp, &
        324.33445041231465_dp, 339.92140931073067_dp, 359.35766828583968_dp ]
    real(dp), parameter :: glw96(96) = [ &
        0.038450363696732846_dp, 0.089515016974761427_dp, 0.14067899788148872_dp, &
        0.19188687852249273_dp, 0.24314706759936516_dp, 0.29447237288152067_dp, &
        0.34587637581306924_dp, 0.39737293524183387_dp, 0.44897609672663907_dp, &
        0.50070008269748301_dp, 0.55255930403619224_dp, 0.60456837884059245_dp, &
        0.6567421542865467_dp, 0.70909573027742556_dp, 0.761644484452767_dp, &
        0.81440409844568762_dp, 0.86739058540746428_dp, 0.92062031887710827_dp, &
        0.97411006310655801_dp, 1.0278770049735162_dp, 1.0819387876313382_dp, &
        1.1363135460618217_dp, 1.1910199447131908_dp, 1.2460772174233841_dp, &
        1.3015052098478581_dp, 1.3573244246329408_dp, 1.4135560695996849_dp, &
        1.4702221092292205_dp, 1.5273453197723161_dp, 1.5849493483375774_dp, &
        1.6430587763528264_dp, 1.7016991878357575_dp, 1.7608972429595333_dp, &
        1.8206807574533157_dp, 1.8810787884410116_dp, 1.9421217273911957_dp, &
        2.003841400933859_dp, 2.0662711803891765_dp, 2.1294461009619341_dp, &
        2.1934029916723312_dp, 2.2581806172356109_dp, 2.323819833259821_dp, &
        2.3903637563168871_dp, 2.4578579506505358_dp, 2.5263506335379629_dp, &
        2.595892901599254_dp, 2.6665389806896056_dp, 2.7383465023960669_dp, &
        2.8113768106125363_dp, 2.8856953022173415_dp, 2.9613718064939212_dp, &
        3.0384810087006326_dp, 3.1171029240758168_dp, 3.1973234296367843_dp, &
        3.2792348623921086_dp, 3.3629366941233836_dp, 3.4485362947341303_dp, &
        3.5361497984011656_dp, 3.6259030894690296_dp, 3.7179329283932199_dp, &
        3.8123882420862651_dp, 3.9094316081240601_dp, 4.009240968533085_dp, &
        4.112011616762584_dp, 4.2179585113518527_dp, 4.3273189823253979_dp, &
        4.4403559123814222_dp, 4.5573614954744812_dp, 4.6786617020508778_dp, &
        4.8046216149607481_dp, 4.9356518459767296_dp, 5.0722163038127084_dp, &
        5.2148416666102992_dp, 5.3641290234258587_dp, 5.5207683025989542_dp, &
        5.6855563188218543_dp, 5.8594195728579823_dp, 6.0434433715511657_dp, &
        6.2389094684368409_dp, 6.4473453655211843_dp, 6.6705898423747927_dp, &
        6.9108814892721719_dp, 7.1709805352457305_dp, 7.4543400075625907_dp, &
        7.7653519553803037_dp, 8.1097114368544378_dp, 8.4949719222725939_dp, &
        8.9314250520540295_dp, 9.4335579784386958_dp, 10.022603115374956_dp, &
        10.731314742026711_dp, 11.613742215968045_dp, 12.767746357494952_dp, &
        14.396481871457588_dp, 17.028114691696207_dp, 22.842059978666043_dp ]
contains
    ! European COS payoff expansion and second cumulant adapted from
    ! Exponentially fitted 64-point rules adapted from QuantLib 1.44.
    ! The real contour, two-scale check and fallback are native safeguards.
    pure elemental function heston_efgl_price(side,spot,strike,maturity,rate,dividend_yield,model, &
                                              tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        real(dp), optional, intent(in) :: tolerance
        type(heston_result) :: out, row(1)
        integer(int64) :: n
        integer :: nf
        call heston_efgl_price_strip([side],spot,[strike],maturity,rate,dividend_yield,model,row,n,nf,tolerance)
        out=row(1)
        out%evaluations=int(n)
    end function

    pure subroutine heston_efgl_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                            evaluations,fallbacks,tolerance)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), optional, intent(in) :: tolerance
        integer, allocatable :: ix(:),todo(:)
        type(heston_result), allocatable :: retry(:)
        complex(dp) :: phi,psi,center,z
        complex(dp) :: atm(64,2),coef(64)
        real(dp) :: tol,nan,w,df,fwd,scale,optw,sigma,rho,c,ktheta,perp,decay
        real(dp) :: offset,freq,norm,root,base,otm,discrepancy,budget,integral(2),mass(2)
        real(dp) :: near_nodes(64,2),xs(64),weights(64),u,cutoff
        integer :: i,j,k,last,n,n0,which,near_cache,otm_side
        integer(int64) :: other
        logical :: asym,near,accepted

        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out=heston_result(nan,nan,qf_invalid,0)
        evaluations=0
        fallbacks=0
        if (size(side)/=size(strike).or.size(out)/=size(strike)) return
        tol=1.e-9_dp
        if (present(tolerance)) tol=tolerance
        if (.not.ieee_is_finite(tol)) return
        if (tol<1.e-13_dp.or.tol>1.e-3_dp) return
        ix=pack([(i,i=1,size(strike))],valid_input(side,spot,strike,maturity,rate,dividend_yield,model))
        if (size(ix)==0) return
        w=terminal_variance(maturity,model)
        if (maturity==0.or.model%sigma==0.or.w==0) then
            call heston_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out,evaluations,fallbacks,tol)
            return
        end if

        fwd=spot*exp((rate-dividend_yield)*maturity)
        df=exp(-rate*maturity)
        sigma=model%sigma
        rho=model%rho
        ktheta=model%kappa*model%theta
        perp=sqrt((1-rho)*(1+rho))
        c=model%v0+maturity*ktheta
        decay=c*perp/sigma
        phi=0
        psi=0
        asym=.false.
        if (maturity>=.15_dp.and.sigma>=1.e-4_dp.and.decay>=1.e-5_dp.and.decay<.15_dp) then
            phi=-c/sigma*cmplx(perp,rho,dp)
            psi=cmplx((model%kappa-.5_dp*rho*sigma)*c+ktheta*log(4*perp**2), &
                      -(rho*(.5_dp*rho*sigma-model%kappa)*c/perp-2*ktheta*atan2(rho,perp)),dp)/sigma**2
            asym=real(psi,dp)<.1_dp.and.abs(real(psi,dp))<=3._dp
        end if

        center=heston_cf(0._dp,0._dp,maturity,model,0,no_jump,0._dp)
        evaluations=1
        optw=w
        if (ieee_is_finite(real(center,dp))) then
            if (real(center,dp)>tiny(w).and.real(center,dp)<1) optw=-8*log(real(center,dp))
        end if
        if (asym) then
            scale=1
        else
            scale=max(.25_dp,min(1000._dp,.25_dp/sqrt(max(tiny(w),.5_dp*w))))
        end if
        near_cache=0
        last=0
        accepted=.false.
        otm=0
        discrepancy=0
        do j=1,size(ix)
            k=ix(j)
            norm=max(fwd,strike(k))
            if (last==0) then
                near=.false.
            else
                near=strike(k)==strike(last)
            end if
            if (near) then
                if (accepted) call finish_efgl(side(k),fwd,strike(k),df,norm,otm,discrepancy,out(k))
                cycle
            end if
            last=k
            accepted=.false.
            freq=log(fwd/strike(k))
            offset=min(fwd,strike(k))/norm
            root=sqrt(offset)
            otm_side=merge(qf_put,qf_call,fwd>=strike(k))
            if (asym) then
                z=.5_dp*(phi+cmplx(0._dp,freq,dp))
                if (abs(z)>2) cycle
                base=offset-root*tail_addback(z,psi)/pi
            else
                base=black_price(otm_side,fwd,strike(k),1._dp,sqrt(optw))/norm
            end if
            near=abs(freq)<.1_dp
            n0=0
            do which=1,2
                u=scale
                if (which==2) u=u*1.35_dp
                cutoff=abs(u*freq)
                if (.not.near.and.cutoff>efgl_omega(size(efgl_omega))) exit
                n=1
                if (.not.near) then
                    n=efgl_closest(cutoff)
                    if (which==2.and.n==n0) then
                        if (n<size(efgl_omega)) then
                            n=n+1
                        else
                            n=n-1
                        end if
                    end if
                    if (n>1) u=efgl_omega(n)/abs(freq)
                end if
                n0=n
                if (near.and.near_cache>=which) then
                    xs=near_nodes(:,which)
                    coef=atm(:,which)
                else
                    ! The tabulated weights already include removal of the
                    ! exponential quadrature weight; do not multiply by exp(x).
                    xs=u*efgl_table(:64,n)
                    weights=u*efgl_table(65:,n)
                    call efgl_nodes(xs,weights,maturity,model,optw,phi,psi,asym,coef)
                    evaluations=evaluations+64
                    if (near) then
                        near_nodes(:,which)=xs
                        atm(:,which)=coef
                        near_cache=which
                    end if
                end if
                integral(which)=sum(real(coef*exp(cmplx(0._dp,xs*freq,dp)),dp))
                mass(which)=sum(abs(coef))
            end do
            if (which<=2) cycle
            if (.not.all(ieee_is_finite([base,integral,mass]))) cycle
            otm=base-root*integral(1)/pi
            discrepancy=2*root*abs(integral(2)-integral(1))/pi &
                       +128*epsilon(1._dp)*(1+maxval(mass))
            budget=tol
            if (discrepancy>budget.or.otm<=discrepancy.or.otm>offset+discrepancy) cycle
            accepted=.true.
            call finish_efgl(side(k),fwd,strike(k),df,norm,otm,discrepancy,out(k))
        end do

        todo=pack(ix,out(ix)%status/=qf_ok)
        fallbacks=size(todo)
        if (fallbacks==0) return
        allocate(retry(fallbacks))
        call heston_tail_price_strip(side(todo),spot,strike(todo),maturity,rate,dividend_yield,model,retry, &
                                      other,n,tol)
        out(todo)=retry
        evaluations=evaluations+other
    end subroutine

    pure elemental integer function efgl_closest(x) result(index)
        real(dp), intent(in) :: x
        integer :: a,b,m
        a=1
        b=size(efgl_omega)
        do while(b-a>1)
            m=(b+a)/2
            if (efgl_omega(m)<=x) then
                a=m
            else
                b=m
            end if
        end do
        index=merge(a,b,x-efgl_omega(a)<=efgl_omega(b)-x)
    end function

    pure subroutine efgl_nodes(x,wt,t,model,w,phi,psi,asym,out)
        real(dp), intent(in) :: x(:),wt(:),t,w
        type(heston_parameters), intent(in) :: model
        complex(dp), intent(in) :: phi,psi
        logical, intent(in) :: asym
        complex(dp), intent(out) :: out(:)
        complex(dp) :: control(size(x))
        real(dp) :: den(size(x))
        den=x*x+.25_dp
        if (asym) then
            control=exp(phi*x+psi)
        else
            control=cmplx(exp(-.5_dp*w*den),0._dp,dp)
        end if
        out=(wt/den)*(heston_cf(x,0._dp,t,model,0,no_jump,0._dp)-control)
    end subroutine

    pure elemental subroutine finish_efgl(side,f,k,df,norm,otm,err,out)
        integer, intent(in) :: side
        real(dp), intent(in) :: f,k,df,norm,otm,err
        type(heston_result), intent(out) :: out
        out=heston_result(df*(norm*otm+max(side*(f-k),0._dp)),df*norm*err,qf_ok,0)
    end subroutine

    ! QuantLib v1.41 coshestonengine.cpp. Copyright (C) 2017 Klaus Spanderen
    ! and (C) 2022 Ignacio Anguita. See licenses/quantlib-heston-cos.txt.
    ! QuantLib 1.44 AsymptoticChF control (real contour, alpha=-1/2).
    ! Shared panel quadrature and a checked fallback are qf-equity additions.
    ! See licenses/quantlib-heston-tail.txt.
    pure elemental function heston_tail_price(side,spot,strike,maturity,rate,dividend_yield,model, &
                                              tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out, rows(1)
        integer(int64) :: evaluations
        integer :: fallbacks

        call heston_tail_price_strip([side],spot,[strike],maturity,rate,dividend_yield,model,rows, &
                                     evaluations,fallbacks,tolerance)
        out = rows(1)
        out%evaluations = int(evaluations)
    end function heston_tail_price

    pure subroutine heston_tail_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                            evaluations,fallbacks,tolerance)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        integer, allocatable :: ix(:), todo(:), locate(:)
        real(dp), allocatable :: freq(:), base(:), total(:), discrepancy(:), v8(:), v16(:)
        type(heston_result), allocatable :: retry(:)
        real(dp) :: nan,tol,df,fwd,budget,c,ktheta,sigma2,rho,decay,s,h,margin,mass,block,prev
        real(dp) :: w,gap,err,tv,notional,left,step,refinement
        complex(dp) :: phi,psi,z
        integer :: i,j,n,k,nf,block_size,inner,attempt
        integer(int64) :: other_evals

        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out = heston_result(nan,nan,qf_invalid,0)
        evaluations = 0
        fallbacks = 0
        if (size(side)/=size(strike).or.size(out)/=size(strike)) return
        tol = 1.e-9_dp
        if (present(tolerance)) tol = tolerance
        if (.not.ieee_is_finite(tol)) return
        if (tol<1.e-13_dp.or.tol>1.e-3_dp) return
        ix = pack([(i,i=1,size(strike))],valid_input(side,spot,strike,maturity,rate,dividend_yield,model))
        if (size(ix)==0) return
        if (maturity==0.or.model%sigma==0.or.terminal_variance(maturity,model)==0) then
            call heston_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                     evaluations,fallbacks,tol,fast_quadrature=.true.)
            return
        end if
        fwd = spot*exp((rate-dividend_yield)*maturity)
        df = exp(-rate*maturity)
        allocate(freq(size(ix)),base(size(ix)),locate(size(ix)))
        locate = 0
        nf = 0
        ! Scope the tail extrapolation to a moderate coefficient and
        ! well-conditioned complex Si/Ci series. Other rows use Fourier.
        if (maturity>=0.15_dp.and.model%sigma>=1.e-4_dp) then
            rho = model%rho
            s = sqrt((1-rho)*(1+rho))
            ktheta = model%kappa*model%theta
            c = model%v0+maturity*ktheta
            sigma2 = model%sigma**2
            decay = c*s/model%sigma
            phi = -c/model%sigma*cmplx(s,rho,dp)
            psi = cmplx((model%kappa-0.5_dp*rho*model%sigma)*c+ktheta*log(4*s*s), &
                        -(rho*(0.5_dp*rho*model%sigma-model%kappa)*c/s-2*ktheta*atan2(rho,s)),dp)/sigma2
            if (decay>=1.e-5_dp.and.decay<=1.0_dp.and.abs(real(psi,dp))<=3.0_dp) then
                do j=1,size(ix)
                    k=ix(j)
                    w=log(fwd/strike(k))
                    z=0.5_dp*(phi+cmplx(0.0_dp,w,dp))
                    if (abs(z)>2.0_dp) cycle
                    if (nf>0) then
                        if (freq(nf)==w) then
                            locate(j)=nf
                            cycle
                        end if
                    end if
                    nf=nf+1
                    freq(nf)=w
                    base(nf)=tail_addback(z,psi)
                    locate(j)=nf
                end do
            end if
        end if

        if (nf>0) then
            ! Initial width limits oscillation over the whole strip and
            ! resolves the denominator poles at a distance 1/2.
            allocate(total(nf),discrepancy(nf),v8(nf),v16(nf))
            h=min(4.0_dp,3.0_dp/max(0.1_dp,maxval(abs(freq(:nf)))+abs(aimag(phi))))
            budget=pi*tol
            refine: do attempt=1,4
                refinement=0.5_dp**(attempt-1)
                left=0
                n=0
                total=0
                discrepancy=0
                block_size=1
                prev=huge(1.0_dp)
                do while (n+block_size<=panel_cap)
                    block=0
                    do inner=1,block_size
                        step=refinement*min(h,0.125_dp+left/2)
                        call tail_panel(x16,w16,left,step,freq(:nf),maturity,model,phi,psi,v16,mass)
                        call tail_panel(x8,w8,left,step,freq(:nf),maturity,model,phi,psi,v8,margin)
                        evaluations=evaluations+24
                        if (.not.all(ieee_is_finite([v16,v8,mass,margin]))) exit refine
                        discrepancy=discrepancy+abs(v16-v8)
                        if (maxval(discrepancy)>budget/8) cycle refine
                        left=left+step
                        total=total+v16
                        block=block+max(mass,margin)
                        n=n+1
                    end do
                    ! Two successive small absolute envelopes, independent of
                    ! strike phase. This is a numerical diagnostic, not a proof.
                    if (left>=32.and.max(prev,block)<budget/16.and.block<=prev) then
                        do i=1,size(ix)
                            k=ix(i)
                            j=locate(i)
                            if (j==0) cycle
                            notional=max(fwd,strike(k))
                            gap=(fwd-strike(k))/notional
                            c=min(fwd,strike(k))/notional
                            s=sqrt(c)
                            tv=c-s*(base(j)+total(j))/pi
                            err=s*(2*discrepancy(j)+4*(prev+block))/pi+128*epsilon(1.0_dp)
                            if (err>tol.or.tv< -err.or.tv>c+err) cycle
                            ! Do not clip away unresolved positive wing values.
                            if (tv<=err) cycle
                            out(k)=heston_result(df*notional*(tv+max(real(side(k),dp)*gap,0.0_dp)), &
                                                 df*notional*err,qf_ok,0)
                        end do
                        exit refine
                    end if
                    prev=block
                    block_size=block_size*2
                end do
                exit refine
            end do refine
        end if
        todo=pack(ix,out(ix)%status/=qf_ok)
        fallbacks=size(todo)
        if (fallbacks==0) return
        allocate(retry(fallbacks))
        call heston_price_strip(side(todo),spot,strike(todo),maturity,rate,dividend_yield,model,retry, &
                                 other_evals,k,tol,fast_quadrature=.true.)
        out(todo)=retry
        evaluations=evaluations+other_evals
    end subroutine heston_tail_price_strip

    pure elemental function tail_addback(z,psi) result(value)
        ! For |z| <= 2 and Re(-z)>0 these entire series plus principal
        ! log(-z) give the necessary complex integrals without a branch crossing.
        complex(dp), intent(in) :: z,psi
        real(dp) :: value
        complex(dp) :: ci,si,ct,st
        real(dp), parameter :: gamma=0.57721566490153286060651209_dp
        integer :: k

        ci=gamma+log(-z)
        si=z
        ct=1.0_dp
        st=z
        do k=1,24
            ct= -ct*z*z/real((2*k-1)*(2*k),dp)
            st= -st*z*z/real((2*k)*(2*k+1),dp)
            ci=ci+ct/(2*k)
            si=si+st/(2*k+1)
        end do
        value=real(exp(psi)*(-2*ci*sin(z)+cos(z)*(pi+2*si)),dp)
    end function tail_addback

    pure subroutine tail_panel(x,w,left,h,freq,t,p,phi,psi,total,mass)
        real(dp), intent(in) :: x(:),w(:),left,h,freq(:),t
        type(heston_parameters), intent(in) :: p
        complex(dp), intent(in) :: phi,psi
        real(dp), intent(out) :: total(:),mass
        integer :: i,j,sgn
        real(dp) :: u,phase
        complex(dp) :: f

        total=0
        mass=0
        do i=1,size(x)
            do sgn=-1,1,2
                u=left+0.5_dp*h*(1+sgn*x(i))
                f=(heston_cf(u,0.0_dp,t,p,0,no_jump,0.0_dp)-exp(u*phi+psi))*(w(i)/(u*u+0.25_dp))
                do j=1,size(freq)
                    phase=u*freq(j)
                    total(j)=total(j)+real(f,dp)*cos(phase)-aimag(f)*sin(phase)
                end do
                mass=mass+abs(f)
            end do
        end do
        total=total*h/2
        mass=mass*h/2
    end subroutine tail_panel

    ! Targeted QuantLib 1.44 AP_Helper angled contour, alpha = -1/2.
    ! See licenses/quantlib-heston-angled.txt.
    pure elemental function heston_angled_price(side,spot,strike,maturity,rate,dividend_yield,model, &
                                                tolerance,automatic) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: automatic
        type(heston_result) :: out,rows(1)
        integer(int64) :: evaluations
        integer :: fallbacks
        call heston_angled_price_strip([side],spot,[strike],maturity,rate,dividend_yield,model,rows, &
                                        evaluations,fallbacks,tolerance,automatic)
        out=rows(1)
        out%evaluations=int(evaluations)
    end function heston_angled_price

    pure elemental logical function heston_angled_select(t,p) result(asym)
        real(dp), intent(in) :: t
        type(heston_parameters), intent(in) :: p
        real(dp) :: c,s2
        asym=.false.
        if (.not. valid_input(qf_call,1._dp,1._dp,t,0._dp,0._dp,p)) return
        if (t<=.15_dp.or.p%sigma<1.e-12_dp) return
        s2=(1-p%rho)*(1+p%rho)
        c=p%v0+t*p%kappa*p%theta
        asym=c*sqrt(s2)/p%sigma<.15_dp .and. &
            ((p%kappa-.5_dp*p%rho*p%sigma)*c+p%kappa*p%theta*log(4*s2))/p%sigma**2<.1_dp
    end function heston_angled_select

    pure subroutine heston_angled_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                              evaluations,fallbacks,tolerance,automatic,tilt,used_asymptotic,accepted)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: automatic
        integer, intent(out), optional :: tilt(:)
        logical, intent(out), optional :: used_asymptotic,accepted(:)
        integer, allocatable :: valid(:),which(:),group(:),retry(:)
        real(dp), allocatable :: freq(:),unique(:),integral(:),errors(:)
        type(heston_result), allocatable :: recalc(:)
        real(dp) :: tol,fwd,df,variance,c,s,rho,ktheta,scale,k,norm,discount_error,value,base,angle,b
        complex(dp) :: phi,psi,z
        logical :: auto,asym,success
        integer :: i,j,m,direction,n,ng,ndup,subfallback,krow
        integer(int64) :: other

        out=heston_result(ieee_value(0._dp,ieee_quiet_nan),ieee_value(0._dp,ieee_quiet_nan),qf_invalid,0)
        evaluations=0
        fallbacks=0
        if (present(tilt)) then
            tilt=0
            if (size(tilt)/=size(strike)) return
        end if
        if (present(used_asymptotic)) used_asymptotic=.false.
        if (present(accepted)) then
            accepted=.false.
            if (size(accepted)/=size(strike)) return
        end if
        if (size(side)/=size(strike).or.size(out)/=size(strike)) return
        tol=1.e-9_dp
        if (present(tolerance)) tol=tolerance
        if (.not.ieee_is_finite(tol)) return
        if (tol<1.e-13_dp.or.tol>1.e-3_dp) return
        valid=pack([(i,i=1,size(strike))],valid_input(side,spot,strike,maturity,rate,dividend_yield,model))
        n=size(valid)
        if (n==0) return
        variance=terminal_variance(maturity,model)
        if (maturity==0.or.model%sigma<1.e-8_dp.or.variance==0) then
            call heston_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                      evaluations,fallbacks,tol,fast_quadrature=.true.)
            return
        end if
        fwd=spot*exp((rate-dividend_yield)*maturity)
        df=exp(-rate*maturity)
        rho=model%rho
        ktheta=model%kappa*model%theta
        c=model%v0+maturity*ktheta
        auto=.false.
        if (present(automatic)) auto=automatic
        asym=auto.and.heston_angled_select(maturity,model)
        if (present(used_asymptotic)) used_asymptotic=asym
        ! The selector in upstream OptimalCV uses unit integration scaling.
        ! Explicit AngledContour scales its integration coordinate.
        scale=1
        if (.not.auto) scale=max(.25_dp,min(1000._dp,.25_dp/sqrt(.5_dp*variance)))
        phi=0
        psi=0
        if (asym) then
            s=sqrt((1-rho)*(1+rho))
            phi=-c/model%sigma*cmplx(s,rho,dp)
            psi=cmplx((model%kappa-.5_dp*rho*model%sigma)*c+ktheta*log(4*s*s), &
                -(rho*(.5_dp*rho*model%sigma-model%kappa)*c/s-2*ktheta*atan2(rho,s)),dp)/model%sigma**2
        end if
        allocate(freq(n),which(n),unique(n))
        do j=1,n
            i=valid(j)
            freq(j)=log(fwd/strike(i))
            which(j)=0
            ! Multiply rather than divide by c; the sign is unchanged.
            if ((rho*c-model%sigma*freq(j))*freq(j)<0) which(j)=merge(1,-1,freq(j)>0)
            if (present(tilt)) tilt(i)=which(j)
        end do

        do direction=-1,1
            group=pack([(j,j=1,n)],which==direction.and.abs(freq)<=4)
            ng=size(group)
            if (ng==0) cycle
            angle=direction*tan(pi/12)
            if (asym) then
                if (abs(real(psi,dp))>3) cycle
                ! Limit the analytic Si/Ci addback to its tested series domain.
                if (any(abs(.5_dp*(phi+cmplx(0._dp,freq(group),dp)))>2)) then
                    group=pack(group,abs(.5_dp*(phi+cmplx(0._dp,freq(group),dp)))<=2)
                    ng=size(group)
                    if (ng==0) cycle
                end if
            end if
            ! Adjacent calls and puts at the same strike share one integral.
            ndup=0
            do j=1,ng
                if (ndup>0) then
                    if (freq(group(j))==unique(ndup)) cycle
                end if
                ndup=ndup+1
                unique(ndup)=freq(group(j))
            end do
            call angled_integrals(unique(:ndup),maturity,model,variance,angle,asym,phi,psi,scale,tol, &
                                   integral,errors,evaluations,success)
            if (.not.success) cycle
            m=0
            do j=1,ng
                krow=group(j)
                if (m==0) then
                    m=1
                else if (freq(krow)/=unique(m)) then
                    m=m+1
                end if
                i=valid(krow)
                k=strike(i)
                norm=max(fwd,k)
                b=min(fwd,k)/norm
                if (asym) then
                    z=.5_dp*(phi+cmplx(0._dp,freq(krow),dp))
                    base=b-sqrt(b)*tail_addback(z,psi)/pi
                else
                    base=black_price(merge(qf_put,qf_call,fwd>=k),fwd/norm,k/norm,1._dp,sqrt(variance))
                end if
                value=base+sqrt(b)*integral(m)/pi
                discount_error=sqrt(b)*errors(m)/pi+128*epsilon(1._dp)
                if (discount_error>tol.or.value<=discount_error.or.value>b+discount_error) cycle
                call finish_efgl(side(i),fwd,k,df,norm,value,discount_error,out(i))
                if (present(accepted)) accepted(i)=.true.
            end do
        end do
        retry=pack(valid,out(valid)%status/=qf_ok)
        fallbacks=size(retry)
        if (fallbacks==0) return
        allocate(recalc(fallbacks))
        call heston_efgl_price_strip(side(retry),spot,strike(retry),maturity,rate,dividend_yield,model,recalc, &
                                    other,subfallback,tol)
        evaluations=evaluations+other
        out(retry)=recalc
    end subroutine heston_angled_price_strip

    pure subroutine angled_integrals(freq,t,p,v,angle,asym,phi,psi,scale,tol,total,err,evaluations,success)
        real(dp), intent(in) :: freq(:),t,v,angle,scale,tol
        type(heston_parameters), intent(in) :: p
        logical, intent(in) :: asym
        complex(dp), intent(in) :: phi,psi
        real(dp), allocatable, intent(out) :: total(:),err(:)
        integer(int64), intent(inout) :: evaluations
        logical, intent(out) :: success
        real(dp) :: left,h,step,prev,block,mm8,mm16,budget,refine
        real(dp) :: ans8(size(freq)),ans16(size(freq))
        integer :: attempt,n,bs,i
        logical :: ok

        allocate(total(size(freq)),err(size(freq)))
        success=.false.
        h=min(12._dp,3._dp/max(.1_dp,maxval(abs(freq))+abs(aimag(phi))))
        budget=pi*tol
        attempts: do attempt=1,4
            refine=.5_dp**(attempt-1)
            left=0
            n=0
            bs=1
            prev=huge(1._dp)
            total=0
            err=0
            do while (n+bs<=panel_cap)
                block=0
                do i=1,bs
                    step=refine*min(h,.125_dp*sqrt(scale)+left/2)
                    call angled_panel(x16,w16,left,step,freq,t,p,v,angle,asym,phi,psi,ans16,mm16,ok)
                    evaluations=evaluations+16
                    if (.not.ok) return
                    call angled_panel(x8,w8,left,step,freq,t,p,v,angle,asym,phi,psi,ans8,mm8,ok)
                    evaluations=evaluations+8
                    if (.not.ok) return
                    err=err+abs(ans16-ans8)
                    if (maxval(err)>budget/8) cycle attempts
                    left=left+step
                    total=total+ans16
                    block=block+max(mm8,mm16)
                    n=n+1
                end do
                if (left>=32.and.max(prev,block)<budget/16.and.block<=prev) then
                    err=2*err+4*(prev+block)
                    success=.true.
                    return
                end if
                prev=block
                bs=2*bs
            end do
            return
        end do attempts
    end subroutine angled_integrals

    pure subroutine angled_panel(x,w,left,h,freq,t,p,v,angle,asym,phi,psi,total,mass,ok)
        real(dp), intent(in) :: x(:),w(:),left,h,freq(:),t,v,angle
        type(heston_parameters), intent(in) :: p
        logical, intent(in) :: asym
        complex(dp), intent(in) :: phi,psi
        real(dp), intent(out) :: total(:),mass
        logical, intent(out) :: ok
        real(dp) :: u,phase,shift,amp
        complex(dp) :: z,jac,payoff,lmod,lcontrol,core
        integer :: i,j,sgn

        ok=.false.
        total=0
        mass=0
        jac=cmplx(1._dp,angle,dp)
        do i=1,size(x)
            do sgn=-1,1,2
                u=left+h*(1+sgn*x(i))/2
                z=u*jac-cmplx(0._dp,.5_dp,dp)
                payoff=w(i)*jac/(z*(z+cmplx(0._dp,1._dp,dp)))
                lmod=angled_log_cf(z,t,p)
                if (asym) then
                    lcontrol=u*jac*phi+psi
                else
                    lcontrol=-.5_dp*v*z*(z+cmplx(0._dp,1._dp,dp))
                end if
                if (.not.all(ieee_is_finite([real(lmod,dp),aimag(lmod),real(lcontrol,dp),aimag(lcontrol)]))) return
                ! Combine the Fourier damping before exponentiating. Keep a
                ! common scale across each tilt group so the CF is shared.
                shift=max(real(lmod,dp),real(lcontrol,dp))
                core=payoff*(exp(lcontrol-shift)-exp(lmod-shift))
                amp=0
                do j=1,size(freq)
                    phase=u*freq(j)
                    if (shift-u*angle*freq(j)>30) return
                    total(j)=total(j)+real(core*cmplx(cos(phase),sin(phase),dp),dp)*exp(shift-u*angle*freq(j))
                    amp=max(amp,exp(shift-u*angle*freq(j)))
                end do
                mass=mass+abs(core)*amp
            end do
        end do
        total=total*h/2
        mass=mass*h/2
        ok=.true.
    end subroutine angled_panel

    pure elemental function angled_log_cf(z,t,p) result(value)
        complex(dp), intent(in) :: z
        real(dp), intent(in) :: t
        type(heston_parameters), intent(in) :: p
        complex(dp) :: value,beta,d,a,quad,y,w,sy,arg
        real(dp) :: sigma2
        sigma2=p%sigma**2
        beta=p%kappa-cmplx(0._dp,p%rho*p%sigma,dp)*z
        quad=z*(z+cmplx(0._dp,1._dp,dp))
        d=sqrt(beta*beta+sigma2*quad)
        if (real(conjg(beta)*d,dp)>0) then
            a=-quad/(beta+d)
        else
            a=(beta-d)/sigma2
        end if
        w=-d*t
        if (abs(w)<.125_dp) then
            sy=-w*(.5_dp+w*(1._dp/6+w*(1._dp/24+w*(1._dp/120+w*(1._dp/720+w*(1._dp/5040+ &
                w*(1._dp/40320+w*(1._dp/362880+w/3628800))))))))
            y=-.5_dp*t*(1-sy)
        else
            y=(exp(w)-1)/(2*d)
            sy=1+2*y/t
        end if
        arg=-sigma2*a*y
        value=p%kappa*p%theta*(a*t*sy-2*log_remainder(arg)/sigma2)+p%v0*quad*y/(1+arg)
    end function angled_log_cf

    pure elemental function heston_cos_price(side,spot,strike,maturity,rate,dividend_yield,model, &
                                              tolerance,terms,width) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance,width
        integer, intent(in), optional :: terms
        type(heston_result) :: out, strip(1)
        integer(int64) :: evaluations
        integer :: fallbacks
        call heston_cos_price_strip([side],spot,[strike],maturity,rate,dividend_yield,model,strip, &
                                    evaluations,fallbacks,tolerance,terms,width)
        out=strip(1)
        out%evaluations=int(evaluations)
    end function

    pure subroutine heston_cos_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                           evaluations,fallbacks,tolerance,terms,width)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance,width
        integer, intent(in), optional :: terms
        integer, allocatable :: ix(:), recover(:), rows(:)
        real(dp), allocatable :: m(:), tv(:), narrow(:), unique_m(:)
        type(heston_result), allocatable :: retry(:)
        real(dp) :: nan,tol,l,df,fwd,mean,variance,h,w,notional,normalized,err,e1,e2
        integer :: n,ns,j,i,k,ret,n1,n2,nu,row,attempt
        integer(int64) :: other_evals
        nan=ieee_value(0.0_dp,ieee_quiet_nan)
        out=heston_result(nan,nan,qf_invalid,0)
        evaluations=0
        fallbacks=0
        if (size(side)/=size(strike).or.size(out)/=size(strike)) return
        tol=1.e-9_dp
        l=16
        n=1024
        if (present(tolerance)) tol=tolerance
        if (present(width)) l=width
        if (present(terms)) n=terms
        if (.not.all(ieee_is_finite([tol,l]))) return
        if (tol<1.e-13_dp.or.tol>1.e-3_dp.or.l<8.or.l>40.or.n<16.or.n>4096) return
        ix=pack([(i,i=1,size(strike))],valid_input(side,spot,strike,maturity,rate,dividend_yield,model))
        if (size(ix)==0) return
        if (maturity==0.or.model%sigma==0.or.terminal_variance(maturity,model)==0) then
            call heston_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                    evaluations,fallbacks,tol)
            return
        end if
        df=exp(-rate*maturity)
        fwd=spot*exp((rate-dividend_yield)*maturity)
        mean=-0.5_dp*terminal_variance(maturity,model)
        variance=cos_log_variance(maturity,model)
        ! Heavy tails (large sigma, slow mean reversion) can defeat the first
        ! interval, so contracts it does not resolve get one retry with twice
        ! the width and term cap before the Fourier fallback.
        do attempt=1,2
            if (attempt==2) then
                ix=pack(ix,out(ix)%status/=qf_ok)
                if (size(ix)==0.or.l>=40) exit
                l=min(40.0_dp,2*l)
                n=min(4096,2*n)
            end if
            if (allocated(rows)) deallocate(rows,unique_m,tv,narrow)
            if (ieee_is_finite(variance)) then
                if (variance>0) then
                    h=l*sqrt(variance)
                    w=0.9375_dp*h
                    ! Compare two integration domains. Never return just intrinsic when
                    ! a kink is outside the retained domain, as the upstream shortcut does.
                    m=log(fwd/strike(ix))
                    recover=pack(ix,abs(m+mean)<0.95_dp*w)
                    if (size(recover)>0.and.h>1.e-100_dp) then
                        m=log(fwd/strike(recover))
                        allocate(rows(size(recover)),unique_m(size(recover)))
                        nu=1
                        unique_m(1)=m(1)
                        rows(1)=1
                        do j=2,size(recover)
                            if (m(j)/=unique_m(nu)) then
                                nu=nu+1
                                unique_m(nu)=m(j)
                            end if
                            rows(j)=nu
                        end do
                        allocate(tv(nu),narrow(nu))
                        ns=max(16,15*n/16)
                        call cos_put_strip(unique_m(:nu),mean,h,maturity,model,n,tol,tv,e1,n1)
                        call cos_put_strip(unique_m(:nu),mean,w,maturity,model,ns,tol,narrow,e2,n2)
                        evaluations=evaluations+n1+n2
                        do j=1,size(recover)
                            i=recover(j)
                            row=rows(j)
                            ! The series is a put in units of discounted strike.
                            ! Convert to time value before restoring the chosen side.
                            notional=max(fwd,strike(i))
                            if (.not.all(ieee_is_finite([tv(row),narrow(row)]))) cycle
                            normalized=tv(row)*strike(i)/notional-max((strike(i)-fwd)/notional,0.0_dp)
                            err=(abs(tv(row)-narrow(row))+e1+e2)*strike(i)/notional+64*epsilon(1.0_dp)
                            if (.not.all(ieee_is_finite([normalized,err]))) cycle
                            if (err>tol.or.normalized< -err.or.normalized>min(fwd,strike(i))/notional+err) cycle
                            ! A numerically unresolved positive tail belongs to the fallback.
                            if (normalized<=err.and.abs(m(j))>0.5_dp*w) cycle
                            out(i)%price=df*(notional*max(normalized,0.0_dp) &
                                           +max(real(side(i),dp)*(fwd-strike(i)),0.0_dp))
                            out(i)%estimated_error=df*notional*err
                            out(i)%status=qf_ok
                        end do
                    end if
                end if
            end if
        end do
        recover=pack(ix,out(ix)%status/=qf_ok)
        fallbacks=size(recover)
        if (fallbacks>0) then
            allocate(retry(fallbacks))
            call heston_price_strip(side(recover),spot,strike(recover),maturity,rate,dividend_yield,model, &
                                    retry,other_evals,ret,tol,fast_quadrature=.true.)
            do k=1,fallbacks
                out(recover(k))=retry(k)
            end do
            evaluations=evaluations+other_evals
        end if
    end subroutine

    pure subroutine cos_put_strip(m,mean,h,t,p,n,tol,value,tail,evaluations)
        real(dp), intent(in) :: m(:),mean,h,t,tol
        type(heston_parameters), intent(in) :: p
        integer, intent(in) :: n
        real(dp), intent(out) :: value(:),tail
        integer, intent(out) :: evaluations
        real(dp) :: a(size(m)),ea(size(m)),z(size(m)),u,b,c,block,prior,coef
        real(dp) :: angle(size(m)),cstep(size(m)),sstep(size(m)),cz(size(m)),sz(size(m)),cp(size(m))
        complex(dp) :: phi
        integer :: k,j
        a=m+mean-h
        ea=exp(a)
        b=1/(2*h)
        do j=1,size(m)
            if (abs(a(j))<0.125_dp) then
                value(j)=b*real(expm1_complex(cmplx(a(j),0.0_dp,dp))-a(j),dp)
            else
                value(j)=b*(ea(j)-1-a(j))
            end if
        end do
        angle=pi*b*a
        cstep=cos(angle)
        sstep=sin(angle)
        cz=1
        sz=0
        tail=1
        block=0
        prior=1
        evaluations=0
        do k=1,n-1
            u=k*pi*b
            ! x-a is the same for each strike. Each Heston characteristic
            ! function value and complex phase is evaluated only once.
            phi=heston_cf(u,h-mean,t,p,-1,no_jump,0.0_dp)
            evaluations=k
            if (.not.all(ieee_is_finite([real(phi,dp),aimag(phi)]))) return
            coef=2*b/(1+u*u)
            c=coef*real(phi,dp)
            if (mod(k,32)==0) then
                z=k*angle
                cz=cos(z)
                sz=sin(z)
            else
                cp=cz*cstep-sz*sstep
                sz=sz*cstep+cz*sstep
                cz=cp
            end if
            value=value+c*(ea-cz-sz/u)
            ! Use an envelope, not the oscillating price contributions, to
            ! decide when two consecutive blocks are negligible.
            block=block+coef*abs(phi)*(2+1/u)
            if (mod(k,8)/=0) cycle
            if (k>=24.and.max(block,prior)<0.0625_dp*tol) then
                tail=block+prior
                return
            end if
            prior=block
            block=0
        end do
    end subroutine

    pure elemental function cos_log_variance(t,p) result(v)
        real(dp), intent(in) :: t
        type(heston_parameters), intent(in) :: p
        real(dp) :: v,k,x,e,s2,b,dt,expected,rev,acc
        integer :: i,j
        k=p%kappa
        x=k*t
        s2=p%sigma**2
        if (x>=0.25_dp) then
            ! Upstream c2 with exponentials rescaled by exp(-2*k*t).
            e=exp(-x)
            v=(s2*(p%theta-2*p%v0)*e**2 &
                +8*k**3*t*p%theta-8*k**2*(p%theta+p%rho*p%sigma*t*p%theta-p%v0) &
                +s2*(-5*p%theta+2*p%v0)+2*k*p%sigma*(8*p%rho*p%theta+p%sigma*t*p%theta-4*p%rho*p%v0) &
                +4*e*(s2*p%theta-2*k**2*(-1+p%rho*p%sigma*t)*(p%theta-p%v0) &
                +k*p%sigma*(p%sigma*t*(p%theta-p%v0)+2*p%rho*(-2*p%theta+p%v0))))/(8*k**3)
        else
            ! Same variance from the stochastic-integral representation,
            ! avoiding cancellation at small k*T, including k=0.
            acc=0
            do i=1,size(x8)
                do j=-1,1,2
                    dt=0.5_dp*t*(1+j*x8(i))
                    rev=k*dt
                    expected=p%v0*exp(-rev)+p%theta*rev*(1-mean_reverted_fraction(rev))
                    b=(t-dt)*(1-mean_reverted_fraction(k*(t-dt)))
                    acc=acc+w8(i)*expected*((p%rho-0.5_dp*p%sigma*b)**2+(1-p%rho**2))
                end do
            end do
            v=0.5_dp*t*acc
        end if
    end function

    pure elemental function heston_price(side,spot,strike,maturity,rate,dividend_yield,model,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        out = fourier_price(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,0.0_dp,tolerance)
    end function heston_price

    pure elemental function bates_price(side,spot,strike,maturity,rate,dividend_yield,model,jumps,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        out = fourier_price(side,spot,strike,maturity,rate,dividend_yield,model,jumps,0.0_dp,tolerance)
    end function bates_price

    pure subroutine heston_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,out, &
                                       evaluations,fallbacks,tolerance,fast_quadrature)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        call fourier_strip(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,0.0_dp,out, &
                           evaluations,fallbacks,tolerance,fast_quadrature)
    end subroutine heston_price_strip

    pure subroutine bates_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,jumps,out, &
                                      evaluations,fallbacks,tolerance,fast_quadrature)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        call fourier_strip(side,spot,strike,maturity,rate,dividend_yield,model,jumps,0.0_dp,out, &
                           evaluations,fallbacks,tolerance,fast_quadrature)
    end subroutine bates_price_strip

    pure elemental function heston_hw_price(side,spot,strike,maturity,rate,dividend_yield,model,hw,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        real(dp) :: w_rate
        w_rate = integrated_rate_variance(maturity,hw)
        out = fourier_price(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,w_rate,tolerance)
    end function heston_hw_price

    pure subroutine heston_hw_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,hw,out, &
                                          evaluations,fallbacks,tolerance,fast_quadrature)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        real(dp) :: w_rate
        w_rate = integrated_rate_variance(maturity,hw)
        call fourier_strip(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,w_rate,out, &
                           evaluations,fallbacks,tolerance,fast_quadrature)
    end subroutine heston_hw_price_strip

    pure elemental function h1_hw_price(side,spot,strike,maturity,rate,dividend_yield,model,hw,rho_sr,tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield,rho_sr
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        real(dp) :: w
        w = h1_hw_variance(maturity,model,hw,rho_sr)
        out = fourier_price(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,w,tolerance)
    end function h1_hw_price

    pure subroutine h1_hw_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,hw,rho_sr,out, &
                                      evaluations,fallbacks,tolerance,fast_quadrature)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield,rho_sr
        type(heston_parameters), intent(in) :: model
        type(heston_hw_rate_parameters), intent(in) :: hw
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        real(dp) :: w
        w = h1_hw_variance(maturity,model,hw,rho_sr)
        call fourier_strip(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,w,out, &
                           evaluations,fallbacks,tolerance,fast_quadrature)
    end subroutine h1_hw_price_strip

    pure elemental function h1_hw_variance(t,p,hw,rho_sr) result(w)
        ! QuantLib 1.41 AnalyticH1HWEngine covariance correction. The fitted
        ! E[sqrt(v)] is A+b*exp(-c*s); the rate-volatility kernel is B(T-s).
        ! Copyright (C) 2012 Klaus Spanderen. See licenses/quantlib-h1-hw.txt.
        real(dp), intent(in) :: t,rho_sr
        type(heston_parameters), intent(in) :: p
        type(heston_hw_rate_parameters), intent(in) :: hw
        real(dp) :: w,w0,a,b,c,v1,df,cs,x,fit_time,diff,m1,m2,cov
        w = -1.0_dp
        if (.not. valid_input(qf_call,1.0_dp,1.0_dp,t,0.0_dp,0.0_dp,p)) return
        if (.not. ieee_is_finite(rho_sr)) return
        if (rho_sr<0 .or. rho_sr>1) return
        if (p%rho**2+rho_sr**2>1.0_dp+4*epsilon(1.0_dp)) return
        w0 = integrated_rate_variance(t,hw)
        if (w0<0) return
        w = w0
        if (t==0 .or. rho_sr==0 .or. hw%rate_vol==0) return
        if (p%v0==0 .and. (p%theta==0 .or. p%kappa==0)) return
        if (p%sigma==0) then
            ! Exact deterministic-variance limit; the source fit is singular.
            cov = hw_deterministic_covariance(t,hw%mean_reversion,p)
        else
            w = -2.0_dp
            if (p%kappa<1.e-12_dp .or. p%theta==0) return
            df = 4*p%kappa*p%theta/p%sigma**2
            if (df>0.5_dp) then
                fit_time = 1.0_dp
                a = sqrt(p%theta-p%sigma**2/(8*p%kappa))
                cs = 0.25_dp*p%sigma**2*hw_b(p%kappa,fit_time)
                x = p%v0*exp(-p%kappa*fit_time)
                v1 = x+cs*(df-1)+0.5_dp*cs*(cs*df)/(x+cs*df)
                if (v1<0) return
                v1 = sqrt(v1)
            else
                fit_time = 1/p%kappa
                if (df<1.e-12_dp) return
                cs = 0.25_dp*p%sigma**2*hw_b(p%kappa,fit_time)
                x = p%v0*exp(-1.0_dp)
                a = sqrt(p%sigma**2/(2*p%kappa))*exp(log_gamma(0.5_dp*(1+df))-log_gamma(0.5_dp*df))
                v1 = h1_cir_mean_sqrt(df,x/cs,cs)
                if (v1<0) return
            end if
            b = sqrt(p%v0)-a
            diff = v1-a
            if (abs(b)<=16*epsilon(1.0_dp)*max(a,sqrt(p%v0))) return
            if (diff==0 .or. sign(1.0_dp,diff)/=sign(1.0_dp,b)) return
            c = (log(abs(b))-log(abs(diff)))/fit_time
            if (c<0) return
            call kernel_moments(hw%mean_reversion*t,m1,m2)
            cov = a*t*t*m1+b*h1_cov_integral(t,hw%mean_reversion,p,c,.false.)
            if (cov<0 .or. .not. ieee_is_finite(cov)) return
        end if
        w = w0+2*hw%rate_vol*rho_sr*cov
    end function h1_hw_variance

    pure elemental function hw_b(speed,t) result(b)
        real(dp), intent(in) :: speed,t
        real(dp) :: b
        b = t
        if (speed*t>epsilon(1.0_dp)) b = -real(expm1_complex(cmplx(-speed*t,0.0_dp,dp)),dp)/speed
    end function hw_b

    pure elemental function h1_cir_mean_sqrt(df,noncentral,cs) result(v)
        ! Poisson mixture of chi-square half moments, using the upstream
        ! unnormalized term cutoff and summing with the Poisson weight in log space.
        real(dp), intent(in) :: df,noncentral,cs
        real(dp) :: v,mu,s,term,log_mu,half_df
        integer :: i
        v = -1
        mu = 0.5_dp*noncentral
        if (mu>256) return  ! Upstream series has a bounded iteration budget.
        half_df = 0.5_dp*df
        term = log_gamma(half_df+0.5_dp)-log_gamma(half_df)
        s = exp(term-mu)
        if (mu>0) then
            log_mu = log(mu)
            do i=1,999
                if (term<=log(real(epsilon(1.0),dp))) exit
                term = term+log_mu+log((half_df+(i-0.5_dp))/(half_df+(i-1)))-log(real(i,dp))
                s = s+exp(term-mu)
            end do
            if (i>=1000) return
        end if
        v = sqrt(2*cs)*s
    end function h1_cir_mean_sqrt

    pure elemental function hw_deterministic_covariance(t,rate_speed,p) result(v)
        ! Integral of the bond loading times the deterministic equity volatility.
        real(dp), intent(in) :: t,rate_speed
        type(heston_parameters), intent(in) :: p
        real(dp) :: v
        v = h1_cov_integral(t,rate_speed,p,0.0_dp,.true.)
    end function hw_deterministic_covariance

    pure elemental function h1_cov_integral(t,rate_speed,p,c,deterministic) result(v)
        ! Numerical integration is once per expiry and avoids divisions by
        ! c-a. Use s=h*z^2, also smoothing the sqrt(s) limit at v0=0.
        real(dp), intent(in) :: t,rate_speed,c
        type(heston_parameters), intent(in) :: p
        logical, intent(in) :: deterministic
        real(dp) :: v,h,step,s,z,wt,vol,m1,m2,rate
        integer :: n,i,j,sgn
        h = t
        if (deterministic) then
            if (p%v0==p%theta .or. p%kappa==0) then
                call kernel_moments(rate_speed*t,m1,m2)
                v = sqrt(p%v0)*t*t*m1
                return
            end if
            rate = p%kappa
        else
            if (c*t>40) h = 40/c
            rate = c
        end if
        n = max(1,ceiling(max(rate,rate_speed)*h/8))
        step = 1.0_dp/n
        v = 0
        do i=0,n-1
            do j=1,size(x16)
                do sgn=-1,1,2
                    z = (i+0.5_dp*(1+sgn*x16(j)))*step
                    s = h*z*z
                    wt = w16(j)*step*h*z
                    if (deterministic) then
                        vol = sqrt(p%v0*exp(-p%kappa*s)+p%theta*p%kappa*hw_b(p%kappa,s))
                    else
                        vol = exp(-c*s)
                    end if
                    v = v+wt*hw_b(rate_speed,t-s)*vol
                end do
            end do
        end do
    end function h1_cov_integral

    pure elemental function integrated_rate_variance(t,hw) result(w)
        real(dp), intent(in) :: t
        type(heston_hw_rate_parameters), intent(in) :: hw
        real(dp) :: w,m1,m2
        w = -1.0_dp
        if (.not. all(ieee_is_finite([t,hw%mean_reversion,hw%rate_vol]))) return
        if (t<0 .or. t>100 .or. hw%mean_reversion<0 .or. hw%mean_reversion>25 .or. &
            hw%rate_vol<0 .or. hw%rate_vol>1) return
        call kernel_moments(hw%mean_reversion*t,m1,m2)
        w = t*(hw%rate_vol*t)**2*m2
    end function integrated_rate_variance

    ! QuantLib v1.41 BatesDoubleExpEngine transform in existing native Fourier quadrature.
    pure elemental function bates_double_exp_price(side,spot,strike,maturity,rate,dividend_yield,model,jumps, &
                                                   tolerance) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_double_exp_jumps), intent(in) :: jumps
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_result(nan,nan,qf_invalid,0)
        if (.not.valid_input(side,spot,strike,maturity,rate,dividend_yield,model)) return
        if (.not.valid_double_exp(jumps,maturity)) return
        if (active_double_exp(jumps)) then
            out=fourier_price(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,0._dp,tolerance,jumps)
        else
            out=heston_price(side,spot,strike,maturity,rate,dividend_yield,model,tolerance)
        end if
    end function

    pure subroutine bates_double_exp_price_strip(side,spot,strike,maturity,rate,dividend_yield,model,jumps,out, &
                                                  evaluations,fallbacks,tolerance,fast_quadrature)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_double_exp_jumps), intent(in) :: jumps
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        real(dp) :: nan
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_result(nan,nan,qf_invalid,0)
        evaluations=0
        fallbacks=0
        if (.not.valid_double_exp(jumps,maturity)) return
        if (active_double_exp(jumps)) then
            call fourier_strip(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,0._dp,out, &
                               evaluations,fallbacks,tolerance,fast_quadrature,jumps)
        else
            call fourier_strip(side,spot,strike,maturity,rate,dividend_yield,model,no_jump,0._dp,out, &
                               evaluations,fallbacks,tolerance,fast_quadrature)
        end if
    end subroutine

    pure elemental function fourier_price(side, spot, strike, maturity, rate, dividend_yield, model, jumps, w_rate, &
                                           tolerance,double_exp) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot, strike, maturity, rate, dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        type(bates_double_exp_jumps), intent(in), optional :: double_exp
        real(dp), intent(in) :: w_rate
        ! Absolute price tolerance as a fraction of the larger discounted notional.
        real(dp), intent(in), optional :: tolerance
        type(heston_result) :: out
        real(dp) :: tol, m, scale, a, b, discount, forward, variance, fraction
        real(dp) :: h, l, v16, v8, mass, block_mass, prev_mass, discrepancy, integral, goal, tv, gap, err
        integer :: n, block_size, i, retry

        out%price = ieee_value(0.0_dp, ieee_quiet_nan)
        out%estimated_error = out%price
        out%status = qf_invalid
        out%evaluations = 0
        if (.not. valid_input(side,spot,strike,maturity,rate,dividend_yield,model)) return
        if (.not. valid_jumps(jumps,maturity)) return
        if (present(double_exp)) then
            if (.not.valid_double_exp(double_exp,maturity)) return
        end if
        tol = 1.0e-10_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol)) return
        if (tol < 1.0e-13_dp .or. tol > 1.0e-3_dp) return

        if (w_rate < 0) then
            if (w_rate == -2.0_dp) out%status = qf_no_convergence
            return
        end if
        if (maturity == 0) then
            out%price = max(real(side,dp)*(spot-strike),0.0_dp)
            out%estimated_error = 0
            out%status = qf_expired
            return
        end if
        discount = exp(-rate*maturity)
        forward = spot*exp((rate-dividend_yield)*maturity)
        ! Keep deterministic variance precise even for tiny kappa*T and v0=0.
        fraction = mean_reverted_fraction(model%kappa*maturity)
        variance = maturity*((1-fraction)*model%v0+fraction*model%theta)
        if (present(double_exp)) then
            ! Positive continuous variance removes the no-jump atom and
            ! lets the existing absolute tail test remain meaningful.
            if (active_double_exp(double_exp).and.variance<=0) then
                out%status=qf_no_convergence
                return
            end if
        end if
        if ((model%sigma == 0 .or. variance == 0).and..not.present(double_exp)) then
            if (active(jumps)) then
                out = poisson_black(side,forward,strike,discount,maturity,variance,jumps,tol)
                return
            end if
            out%price = black_price(side,forward,strike,discount,sqrt(variance+w_rate))
            out%estimated_error = 0
            out%status = qf_ok
            if (.not. ieee_is_finite(out%price)) then
                out%status = qf_no_convergence
                out%estimated_error = out%price
            end if
            return
        end if

        variance = variance+w_rate
        out%status = qf_no_convergence
        ! Scale by max discounted notional; compute time value first, then parity.
        scale = discount*max(forward,strike)
        a = forward/max(forward,strike)
        b = strike/max(forward,strike)
        gap = a-b
        if (abs(gap) < 0.1_dp) then
            m = real(clog1p(cmplx((forward-strike)/strike,0.0_dp,dp)),dp)
        else
            m = log(forward/strike)
        end if
        h = min(8.0_dp,1.0_dp/max(abs(m)+sqrt(variance)+0.5_dp*variance,0.01_dp))
        goal = pi*tol
        refine: do retry = 0, 8
            if (retry > 0) h = 0.5_dp*h
            integral = 0
            discrepancy = 0
            n = 0
            block_size = 1
            prev_mass = huge(1.0_dp)
            do while (n+block_size <= panel_cap)
                block_mass = 0
                do i = 1, block_size
                    l = n*h
                    call panel(x16,w16,l,h,m,a,b,maturity,model,jumps,w_rate,v16,mass,double_exp)
                    call panel(x8,w8,l,h,m,a,b,maturity,model,jumps,w_rate,v8,err,double_exp)
                    out%evaluations = out%evaluations+48
                    if (.not. all(ieee_is_finite([v16,v8,mass]))) return
                    integral = integral+v16
                    discrepancy = discrepancy+abs(v16-v8)
                    if (discrepancy > 0.4_dp*goal) cycle refine
                    block_mass = block_mass+mass
                    n = n+1
                end do
                ! Two successive small dyadic blocks limit false convergence at an oscillation zero.
                if (max(block_mass,prev_mass) < 0.25_dp*goal) then
                    err = (discrepancy+block_mass+prev_mass)/pi + 32*epsilon(1.0_dp)
                    if (err > tol) return
                    tv = integral/pi-0.5_dp*abs(gap)
                    if (tv < -err .or. tv > min(a,b)+err) return
                    out%price = scale*(max(real(side,dp)*gap,0.0_dp)+max(0.0_dp,min(min(a,b),tv)))
                    out%estimated_error = scale*err
                    out%status = qf_ok
                    return
                end if
                prev_mass = block_mass
                block_size = 2*block_size
            end do
            return ! Frequency budget exhausted; finer panels would shorten coverage.
        end do refine
    end function fourier_price

    pure elemental logical function valid_input(side,spot,strike,maturity,rate,dividend_yield,model) result(valid)
        integer, intent(in) :: side
        real(dp), intent(in) :: spot,strike,maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        valid = .false.
        if (side /= qf_call .and. side /= qf_put) return
        if (.not. all(ieee_is_finite([spot, strike, maturity, rate, dividend_yield, &
            model%v0, model%kappa, model%theta, model%sigma, model%rho]))) return
        if (min(spot,strike) < 1.0e-80_dp .or. max(spot,strike) > 1.0e80_dp) return
        if (maturity < 0 .or. maturity > 100 .or. max(abs(rate),abs(dividend_yield)) > 100) return
        if (max(abs(rate),abs(dividend_yield))*maturity > 40) return
        if (min(model%v0,model%kappa,model%theta,model%sigma) < 0) return
        if (max(model%v0,model%kappa,model%theta,model%sigma) > 100 .or. abs(model%rho) >= 1) return
        if (model%sigma > 0 .and. model%sigma < 1.0e-20_dp) return
        valid = .true.
    end function valid_input

    ! Common maturity and carry. Per-contract quality/status stays independent.
    pure subroutine fourier_strip(side,spot,strike,maturity,rate,dividend_yield,model,jumps,w_rate,out, &
                                       evaluations,fallbacks,tolerance,fast_quadrature,double_exp)
        integer, intent(in) :: side(:)
        real(dp), intent(in) :: spot,strike(:),maturity,rate,dividend_yield
        type(heston_parameters), intent(in) :: model
        type(bates_jumps), intent(in) :: jumps
        type(bates_double_exp_jumps), intent(in), optional :: double_exp
        real(dp), intent(in) :: w_rate
        type(heston_result), intent(out) :: out(:)
        integer(int64), intent(out) :: evaluations
        integer, intent(out) :: fallbacks
        real(dp), intent(in), optional :: tolerance
        logical, intent(in), optional :: fast_quadrature
        real(dp), allocatable :: m(:),a(:),b(:),scale(:),integral(:),discrepancy(:),v16(:),v8(:)
        integer, allocatable :: ix(:)
        real(dp) :: nan,tol,h,l,variance,fraction,forward,discount,notional,goal
        real(dp) :: block_mass,prev_mass,mass,dummy,err,gap,tv,freq_scale
        integer :: k,j,n,block_size,i,retry
        logical :: fast
        fast = .false.
        if (present(fast_quadrature)) fast = fast_quadrature
        evaluations = 0
        fallbacks = 0
        nan = ieee_value(0.0_dp,ieee_quiet_nan)
        out = heston_result(nan,nan,qf_invalid,0)
        if (size(side) /= size(strike) .or. size(out) /= size(strike)) return
        tol = 1.0e-10_dp
        if (present(tolerance)) tol = tolerance
        if (.not. ieee_is_finite(tol)) return
        if (tol < 1.0e-13_dp .or. tol > 1.0e-3_dp) return
        ix = pack([(i,i=1,size(strike))],valid_input(side,spot,strike,maturity,rate,dividend_yield,model))
        if (size(ix) == 0) return
        if (.not. valid_jumps(jumps,maturity)) return
        if (present(double_exp)) then
            if (.not.valid_double_exp(double_exp,maturity)) return
        end if
        if (w_rate < 0) then
            if (w_rate == -2.0_dp) out(ix)%status = qf_no_convergence
            return
        end if
        fraction = mean_reverted_fraction(model%kappa*maturity)
        variance = maturity*((1-fraction)*model%v0+fraction*model%theta)
        if (maturity == 0 .or. variance == 0 .or. (model%sigma == 0.and..not.present(double_exp))) then
            do j = 1, size(ix)
                k = ix(j)
                out(k) = fourier_price(side(k),spot,strike(k),maturity,rate,dividend_yield,model,jumps,w_rate,tol,double_exp)
            end do
            return
        end if
        discount = exp(-rate*maturity)
        forward = spot*exp((rate-dividend_yield)*maturity)
        variance = variance+w_rate
        allocate(m(size(ix)),a(size(ix)),b(size(ix)),scale(size(ix)),integral(size(ix)), &
                 discrepancy(size(ix)),v16(size(ix)),v8(size(ix)))
        do j = 1, size(ix)
            k = ix(j)
            out(k)%status = qf_no_convergence
            notional = max(forward,strike(k))
            scale(j) = discount*notional
            a(j) = forward/notional
            b(j) = strike(k)/notional
            if (abs(a(j)-b(j)) < 0.1_dp) then
                m(j) = real(clog1p(cmplx((forward-strike(k))/strike(k),0.0_dp,dp)),dp)
            else
                m(j) = log(forward/strike(k))
            end if
        end do
        h = min(8.0_dp,1.0_dp/max(maxval(abs(m))+sqrt(variance)+0.5_dp*variance,0.01_dp))
        goal = pi*tol
        if (fast) then
            freq_scale = max(0.125_dp,min(64.0_dp,0.25_dp/sqrt(variance)))
            call strip_laguerre(glx64,glw64,freq_scale,m,a,b,maturity,model,jumps,w_rate,v8,double_exp)
            call strip_laguerre(glx96,glw96,freq_scale,m,a,b,maturity,model,jumps,w_rate,v16,double_exp)
            evaluations = evaluations+320
            if (all(ieee_is_finite([v16,v8]))) then
                discrepancy = abs(v16-v8)
                if (maxval(discrepancy) <= 0.25_dp*goal) then
                    do j = 1,size(ix)
                        k = ix(j)
                        gap = a(j)-b(j)
                        err = discrepancy(j)/pi+32*epsilon(1.0_dp)
                        tv = v16(j)/pi-0.5_dp*abs(gap)
                        if (tv < -err .or. tv > min(a(j),b(j))+err) exit
                        out(k)%price = scale(j)*(max(real(side(k),dp)*gap,0.0_dp)+max(0.0_dp,min(min(a(j),b(j)),tv)))
                        out(k)%estimated_error = scale(j)*err
                        out(k)%status = qf_ok
                    end do
                    if (all(out(ix)%status == qf_ok)) return
                    out(ix)%status = qf_no_convergence
                    out(ix)%price = nan
                    out(ix)%estimated_error = nan
                end if
            end if
        end if
        refine: do retry = 0,8
            if (retry > 0) h = 0.5_dp*h
            integral = 0
            discrepancy = 0
            n = 0
            block_size = 1
            prev_mass = huge(1.0_dp)
            do while (n+block_size <= panel_cap)
                block_mass = 0
                do i = 1, block_size
                    l = n*h
                    call strip_panel(x16,w16,l,h,m,a,b,maturity,model,jumps,w_rate,v16,mass,double_exp)
                    call strip_panel(x8,w8,l,h,m,a,b,maturity,model,jumps,w_rate,v8,dummy,double_exp)
                    evaluations = evaluations+48
                    if (.not. all(ieee_is_finite([v16,v8,mass]))) exit refine
                    integral = integral+v16
                    discrepancy = discrepancy+abs(v16-v8)
                    if (maxval(discrepancy) > 0.4_dp*goal) cycle refine
                    block_mass = block_mass+mass
                    n = n+1
                end do
                if (max(block_mass,prev_mass) < 0.25_dp*goal) then
                    do j = 1, size(ix)
                        k = ix(j)
                        err = (discrepancy(j)+block_mass+prev_mass)/pi+32*epsilon(1.0_dp)
                        if (err > tol) cycle
                        gap = a(j)-b(j)
                        tv = integral(j)/pi-0.5_dp*abs(gap)
                        if (tv < -err .or. tv > min(a(j),b(j))+err) cycle
                        out(k)%price = scale(j)*(max(real(side(k),dp)*gap,0.0_dp)+max(0.0_dp,min(min(a(j),b(j)),tv)))
                        out(k)%estimated_error = scale(j)*err
                        out(k)%status = qf_ok
                    end do
                    exit refine
                end if
                prev_mass = block_mass
                block_size = 2*block_size
            end do
            exit refine
        end do refine
        do j = 1, size(ix)
            k = ix(j)
            if (out(k)%status == qf_ok) cycle
            out(k) = fourier_price(side(k),spot,strike(k),maturity,rate,dividend_yield,model,jumps,w_rate,tol,double_exp)
            evaluations = evaluations+out(k)%evaluations
            fallbacks = fallbacks+1
        end do
    end subroutine fourier_strip

    pure subroutine strip_laguerre(x,w,scale,m,a,b,t,p,jumps,w_rate,total,double_exp)
        real(dp), intent(in) :: x(:),w(:),scale,m(:),a(:),b(:),t
        type(heston_parameters), intent(in) :: p
        type(bates_jumps), intent(in) :: jumps
        type(bates_double_exp_jumps), intent(in), optional :: double_exp
        real(dp), intent(in) :: w_rate
        real(dp), intent(out) :: total(:)
        complex(dp) :: f1,f2
        real(dp) :: u,phase,re,im
        integer :: i,j
        total = 0
        do i=1,size(x)
            u = scale*x(i)
            f1 = heston_cf(u,0.0_dp,t,p,1,jumps,w_rate,double_exp)
            f2 = heston_cf(u,0.0_dp,t,p,-1,jumps,w_rate,double_exp)
            do j=1,size(m)
                phase = u*m(j)
                re = a(j)*real(f1,dp)-b(j)*real(f2,dp)
                im = a(j)*aimag(f1)-b(j)*aimag(f2)
                total(j) = total(j)+(w(i)/x(i))*(re*sin(phase)+im*cos(phase))
            end do
        end do
    end subroutine strip_laguerre

    pure subroutine strip_panel(x,w,l,h,m,a,b,t,p,jumps,w_rate,total,mass,double_exp)
        real(dp), intent(in) :: x(:),w(:),l,h,m(:),a(:),b(:),t
        type(heston_parameters), intent(in) :: p
        type(bates_jumps), intent(in) :: jumps
        type(bates_double_exp_jumps), intent(in), optional :: double_exp
        real(dp), intent(in) :: w_rate
        real(dp), intent(out) :: total(:),mass
        real(dp) :: u,c,s,phase,re,im
        complex(dp) :: f1,f2
        integer :: i,j,sgn
        total = 0
        mass = 0
        do i = 1,size(x)
            do sgn = -1,1,2
                u = l+0.5_dp*h*(1+sgn*x(i))
                f1 = heston_cf(u,0.0_dp,t,p,1,jumps,w_rate,double_exp)
                f2 = heston_cf(u,0.0_dp,t,p,-1,jumps,w_rate,double_exp)
                do j = 1,size(m)
                    re = a(j)*real(f1,dp)-b(j)*real(f2,dp)
                    im = a(j)*aimag(f1)-b(j)*aimag(f2)
                    phase = u*m(j)
                    c = cos(phase)
                    s = sin(phase)
                    total(j) = total(j)+w(i)*(re*s+im*c)/u
                end do
                ! a and b <= 1. Shared conservative envelope for every strike.
                mass = mass+w(i)*(abs(f1)+abs(f2))/u
            end do
        end do
        total = 0.5_dp*h*total
        mass = 0.5_dp*h*mass
    end subroutine strip_panel

    pure elemental function mean_reverted_fraction(x) result(f)
        real(dp), intent(in) :: x
        real(dp) :: f
        if (x < 0.01_dp) then
            f = x*(0.5_dp+x*(-1.0_dp/6+x*(1.0_dp/24+x*(-1.0_dp/120+x*(1.0_dp/720-x/5040)))))
        else
            f = 1-(1-exp(-x))/x
        end if
    end function mean_reverted_fraction

    pure subroutine panel(x,w,l,h,m,a,b,t,p,jumps,w_rate,total,mass,double_exp)
        real(dp), intent(in) :: x(:), w(:), l, h, m, a, b, t
        type(heston_parameters), intent(in) :: p
        type(bates_jumps), intent(in) :: jumps
        type(bates_double_exp_jumps), intent(in), optional :: double_exp
        real(dp), intent(in) :: w_rate
        real(dp), intent(out) :: total, mass
        real(dp) :: u, d, e
        integer :: i, s
        total = 0
        mass = 0
        do i = 1, size(x)
            do s = -1, 1, 2
                u = l+0.5_dp*h*(1+s*x(i))
                call integrand(u,m,a,b,t,p,jumps,w_rate,d,e,double_exp)
                total = total+w(i)*d
                mass = mass+w(i)*e
            end do
        end do
        total = 0.5_dp*h*total
        mass = 0.5_dp*h*mass
    end subroutine panel

    pure subroutine integrand(u,m,a,b,t,p,jumps,w_rate,value,envelope,double_exp)
        real(dp), intent(in) :: u,m,a,b,t
        type(heston_parameters), intent(in) :: p
        type(bates_jumps), intent(in) :: jumps
        type(bates_double_exp_jumps), intent(in), optional :: double_exp
        real(dp), intent(in) :: w_rate
        real(dp), intent(out) :: value,envelope
        complex(dp) :: f1, f2
        f1 = heston_cf(u,m,t,p,1,jumps,w_rate,double_exp)
        f2 = heston_cf(u,m,t,p,-1,jumps,w_rate,double_exp)
        value = (a*aimag(f1)-b*aimag(f2))/u
        envelope = (a*abs(f1)+b*abs(f2))/u
    end subroutine integrand

    ! QuantLib HestonRNDCalculator (v1.41): log spot centered at log forward,
    ! cash-measure density and CDF by Fourier inversion. Native quadrature
    ! reuses the paired Gauss rules and stable characteristic function here.
    pure elemental function heston_terminal_law(log_spot,forward,maturity,model,tolerance) result(out)
        real(dp), intent(in) :: log_spot,forward,maturity
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        type(heston_terminal_result) :: out
        real(dp) :: nan,tol,variance,center,y,z,sd,log_pdf,v(2),err(2)
        logical :: ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_terminal_result(nan,nan,nan,nan,nan,.false.,qf_invalid,0)
        tol=1.e-9_dp
        if (present(tolerance)) tol=tolerance
        if (.not. ieee_is_finite(log_spot)) return
        if (abs(log_spot)>300) return
        if (.not. valid_terminal(forward,maturity,model,tol)) return
        variance=terminal_variance(maturity,model)
        center=log(forward)
        if (variance==0) then
            out%cdf=merge(0._dp,1._dp,log_spot<center)
            out%cdf_error=0
            out%atom=.true.
            out%status=qf_ok
            return
        end if
        y=log_spot-center
        if (model%sigma==0) then
            sd=sqrt(variance)
            z=normal_coordinate(y,variance)
            log_pdf=exp(-.5_dp*z*z)/sqrt(2*pi)/sd
            out=heston_terminal_result(.5_dp*erfc(-z/sqrt(2._dp)),log_pdf,log_pdf*exp(-log_spot), &
                0._dp,0._dp,.false.,qf_ok,0)
            return
        end if
        out%status=qf_no_convergence
        call terminal_integrals(y,maturity,model,variance,tol,.true.,v,err,out%evaluations,ok)
        if (.not. ok) return
        if (v(1)<-err(1) .or. v(1)>1+err(1) .or. v(2)<-err(2)) return
        out=heston_terminal_result(max(0._dp,min(1._dp,v(1))),max(0._dp,v(2)),max(0._dp,v(2))*exp(-log_spot), &
            err(1),err(2),.false.,qf_ok,out%evaluations)
    end function heston_terminal_law

    pure elemental function heston_terminal_quantile(probability,forward,maturity,model,tolerance) result(out)
        real(dp), intent(in) :: probability,forward,maturity
        type(heston_parameters), intent(in) :: model
        real(dp), intent(in), optional :: tolerance
        type(heston_quantile_result) :: out
        real(dp) :: nan,tol,variance,center,half,lo,hi,mid,v,err,vl,vh,goal,gap,x
        integer :: i,ne
        logical :: ok
        nan=ieee_value(0._dp,ieee_quiet_nan)
        out=heston_quantile_result(nan,nan,nan,.false.,qf_invalid,0)
        tol=1.e-9_dp
        if (present(tolerance)) tol=tolerance
        if (.not. ieee_is_finite(probability)) return
        if (probability<=0 .or. probability>=1) return
        if (.not. valid_terminal(forward,maturity,model,tol)) return
        variance=terminal_variance(maturity,model)
        center=log(forward)
        if (variance==0) then
            out=heston_quantile_result(center,forward,0._dp,.true.,qf_ok,0)
            return
        end if
        out%status=qf_no_convergence
        gap=min(probability,1-probability)
        goal=min(tol,1.e-3_dp*gap)
        if (goal<1.e-13_dp) return
        ! Seed with expected integrated variance, then expand without
        ! a distribution-shape assumption. Only the CDF is needed here.
        half=max(1.e-8_dp,3*sqrt(variance))
        do i=1,50
            lo=max(-300._dp-center,-variance/2-half)
            hi=min(300._dp-center,-variance/2+half)
            if (lo>=hi) return
            call terminal_cdf(lo,maturity,model,variance,goal,vl,ne,ok)
            out%evaluations=out%evaluations+ne
            if (.not. ok) return
            call terminal_cdf(hi,maturity,model,variance,goal,vh,ne,ok)
            out%evaluations=out%evaluations+ne
            if (.not. ok) return
            if (vl < probability .and. vh > probability) exit
            if (lo==-300._dp-center .and. hi==300._dp-center) return
            half=2*half
        end do
        if (i>50) return
        do i=1,100
            mid=lo+(hi-lo)/2
            call terminal_cdf(mid,maturity,model,variance,goal,v,ne,ok,err)
            out%evaluations=out%evaluations+ne
            if (.not. ok) return
            if (abs(v-probability)+err<=goal) then
                x=mid+center
                ! Recheck the rounded return coordinate. The error can
                ! matter when the law is narrower than a log-spot ulp.
                if (x-center/=mid) then
                    call terminal_cdf(x-center,maturity,model,variance,goal,v,ne,ok,err)
                    out%evaluations=out%evaluations+ne
                    if (.not.ok .or. abs(v-probability)+err>goal) return
                end if
                out=heston_quantile_result(x,exp(x),abs(v-probability)+err,.false.,qf_ok,out%evaluations)
                return
            end if
            if (mid==lo .or. mid==hi) return
            if (v<probability) then
                lo=mid
            else
                hi=mid
            end if
        end do
    end function heston_terminal_quantile

    pure elemental logical function valid_terminal(forward,t,p,tol) result(ok)
        real(dp), intent(in) :: forward,t,tol
        type(heston_parameters), intent(in) :: p
        ok=.false.
        if (.not. ieee_is_finite(tol)) return
        if (tol<1.e-13_dp .or. tol>1.e-4_dp) return
        ok=valid_input(qf_call,forward,forward,t,0._dp,0._dp,p)
    end function

    pure elemental real(dp) function terminal_variance(t,p) result(v)
        real(dp), intent(in) :: t
        type(heston_parameters), intent(in) :: p
        real(dp) :: frac
        frac=mean_reverted_fraction(p%kappa*t)
        v=t*((1-frac)*p%v0+frac*p%theta)
    end function

    pure elemental real(dp) function normal_coordinate(y,v) result(z)
        real(dp), intent(in) :: y,v
        real(dp) :: scale,offset
        scale=sqrt(v)
        offset=y+v/2
        ! At 40 standard deviations the normal tail is below DP range.
        z=max(-40*scale,min(40*scale,offset))/scale
    end function

    pure subroutine terminal_cdf(y,t,p,variance,tol,cdf,n,ok,error)
        real(dp), intent(in) :: y,t,variance,tol
        type(heston_parameters), intent(in) :: p
        real(dp), intent(out) :: cdf
        integer, intent(out) :: n
        logical, intent(out) :: ok
        real(dp), optional, intent(out) :: error
        real(dp) :: v(2),err(2)
        n=0
        if (p%sigma==0) then
            cdf=.5_dp*erfc(-normal_coordinate(y,variance)/sqrt(2._dp))
            ok=.true.
            if (present(error)) error=0
        else
            call terminal_integrals(y,t,p,variance,tol/4,.false.,v,err,n,ok)
            cdf=v(1)
            if (present(error)) error=err(1)
        end if
    end subroutine

    pure subroutine terminal_integrals(y,t,p,variance,tol,pdf,v,err,evals,ok)
        real(dp), intent(in) :: y,t,variance,tol
        logical, intent(in) :: pdf
        type(heston_parameters), intent(in) :: p
        real(dp), intent(out) :: v(2),err(2)
        integer, intent(out) :: evals
        logical, intent(out) :: ok
        real(dp) :: h,l,goal(2),sumv(2),diff(2),mass(2),block(2),prev(2),a(2),b(2),discard(2)
        integer :: retry,n,bs,i
        evals=0
        ok=.false.
        v=0
        err=0
        ! Control absolute error in CDF and log-density separately.
        goal=pi*tol*[1._dp, max(1._dp,1/sqrt(variance))]
        h=min(32._dp,1/max(abs(y)+.5_dp*variance+sqrt(variance),1.e-2_dp))
        refine: do retry=0,6
            if (retry>0) h=h/2
            sumv=0
            diff=0
            prev=huge(1._dp)
            n=0
            bs=1
            do while(n+bs<=panel_cap)
                block=0
                do i=1,bs
                    l=n*h
                    call terminal_panel(x16,w16,l,h,y,t,p,pdf,a,mass)
                    call terminal_panel(x8,w8,l,h,y,t,p,pdf,b,discard)
                    evals=evals+24
                    if (.not. all(ieee_is_finite([a,b,mass]))) return
                    sumv=sumv+a
                    diff=diff+abs(a-b)
                    if (any(diff>.4_dp*goal)) cycle refine
                    block=block+mass
                    n=n+1
                end do
                if (all(max(block,prev)<.25_dp*goal)) then
                    v=[.5_dp,0._dp]+sumv/pi
                    err=(diff+prev+block)/pi+16*epsilon(1._dp)*max(1._dp,abs(v))
                    ok=all(err<=goal/pi)
                    return
                end if
                prev=block
                bs=2*bs
            end do
            return
        end do refine
    end subroutine

    pure subroutine terminal_panel(x,w,l,h,y,t,p,pdf,total,mass)
        real(dp), intent(in) :: x(:),w(:),l,h,y,t
        logical, intent(in) :: pdf
        type(heston_parameters), intent(in) :: p
        real(dp), intent(out) :: total(2),mass(2)
        real(dp) :: u,term(2),amp
        complex(dp) :: phi
        integer :: i,side
        total=0
        mass=0
        do i=1,size(x)
            do side=-1,1,2
                u=l+h*(1+side*x(i))/2
                phi=heston_cf(u,-y,t,p,-1,no_jump,0._dp)
                amp=abs(phi)
                term=[-aimag(phi)/u,0._dp]
                if (pdf) term(2)=real(phi,dp)
                total=total+w(i)*term
                mass(1)=mass(1)+w(i)*amp/u
                if (pdf) mass(2)=mass(2)+w(i)*amp
            end do
        end do
        total=h*total/2
        mass=h*mass/2
    end subroutine

    pure elemental function heston_cf(u,m,t,p,j,jumps,w_rate,double_exp) result(f)
        real(dp), intent(in) :: u,m,t
        type(heston_parameters), intent(in) :: p
        type(bates_jumps), intent(in) :: jumps
        type(bates_double_exp_jumps), intent(in), optional :: double_exp
        real(dp), intent(in) :: w_rate
        integer, intent(in) :: j
        complex(dp) :: f, beta, d, r_scaled, z, y, sy, arg, exponent, quad
        real(dp) :: sigma2,w
        if (p%sigma==0) then
            w=mean_reverted_fraction(p%kappa*t)
            w=t*((1-w)*p%v0+w*p%theta)+w_rate
            exponent=0.5_dp*w*cmplx(-u*u,j*u,dp)+cmplx(0._dp,u*m,dp)
            if (present(double_exp)) exponent=exponent+double_exp_factor(u,t,j,double_exp)
            f=exp(exponent)
            return
        end if
        sigma2 = p%sigma**2
        quad = cmplx(u*u,-j*u,dp)
        beta = cmplx(p%kappa-merge(p%rho*p%sigma,0.0_dp,j == 1),-p%rho*p%sigma*u,dp)
        if (j==0) then  ! normalized Heston transform at u-i/2
            quad = cmplx(u*u+0.25_dp,0.0_dp,dp)
            beta = cmplx(p%kappa-0.5_dp*p%rho*p%sigma,-p%rho*p%sigma*u,dp)
        end if
        d = sqrt(beta*beta+sigma2*quad)
        ! (beta-d)/sigma^2, rationalized when beta and d point the same way.
        if (real(conjg(beta)*d,dp) > 0) then
            r_scaled = -quad/(beta+d)
        else
            r_scaled = (beta-d)/sigma2
        end if
        z = -d*t
        if (abs(z) < 0.125_dp) then
            ! sy = 1 - expm1(z)/z, evaluated without cancellation.
            sy = -z*(0.5_dp+z*(1.0_dp/6+z*(1.0_dp/24+z*(1.0_dp/120+z*(1.0_dp/720+ &
                z*(1.0_dp/5040+z*(1.0_dp/40320+z*(1.0_dp/362880+z/3628800))))))))
            y = -0.5_dp*t*(1-sy)
        else
            y = (exp(z)-1)/(2*d)
            sy = 1+2*y/t
        end if
        arg = -sigma2*r_scaled*y
        ! (r*t - 2*log(1+arg))/sigma^2, with the linear log term removed.
        exponent = (p%kappa*p%theta)*(r_scaled*t*sy-2*log_remainder(arg)/sigma2) &
                  + p%v0*quad*y/(1+arg) + cmplx(0.0_dp,u*m,dp)
        if (active(jumps)) exponent = exponent+bates_log_factor(u,t,j,jumps)
        if (present(double_exp)) exponent=exponent+double_exp_factor(u,t,j,double_exp)
        ! Independent rate factor: QuantLib 1.41 AnalyticHestonHullWhiteEngine
        ! addOnTerm, with j=+1 (stock tilt) or -1 (cash tilt).
        ! Copyright (C) 2007 Klaus Spanderen and StatPro Italia srl.
        ! See licenses/quantlib-heston-hull-white.txt.
        if (w_rate > 0) exponent = exponent+0.5_dp*w_rate*cmplx(-u*u,j*u,dp)
        if (real(exponent,dp) > 1.0e-6_dp) then
            f = cmplx(ieee_value(0.0_dp,ieee_quiet_nan),0.0_dp,dp)
        else
            f = exp(exponent)
        end if
    end function heston_cf

    pure elemental function clog1p(z) result(w)
        complex(dp), intent(in) :: z
        complex(dp) :: w
        w = z+log_remainder(z)
    end function clog1p

    pure elemental function log_remainder(z) result(w)
        complex(dp), intent(in) :: z
        complex(dp) :: w
        integer :: k
        if (abs(z) < 0.125_dp) then
            w = 0
            do k = 18, 2, -1
                w = real((-1)**(k-1),dp)/k+z*w
            end do
            w = z*z*w
        else
            w = log(1+z)-z
        end if
    end function log_remainder
    pure elemental logical function valid_jumps(j,t) result(valid)
        type(bates_jumps), intent(in) :: j
        real(dp), intent(in) :: t
        real(dp) :: count_mean,eta
        valid = .false.
        if (.not. all(ieee_is_finite([j%intensity,j%log_mean,j%log_stddev]))) return
        if (j%intensity < 0 .or. j%intensity > 100 .or. abs(j%log_mean) > 2) return
        if (j%log_stddev < 0 .or. j%log_stddev > 2) return
        count_mean = j%intensity*t
        if (count_mean > 80) return
        eta = j%log_mean+0.5_dp*j%log_stddev**2
        if (count_mean*exp(eta) > 300) return
        valid = .true.
    end function valid_jumps

    pure elemental logical function active(j) result(flag)
        type(bates_jumps), intent(in) :: j
        flag = j%intensity > 0 .and. (j%log_mean /= 0 .or. j%log_stddev /= 0)
    end function active

    pure elemental function expm1_complex(z) result(w)
        complex(dp), intent(in) :: z
        complex(dp) :: w
        integer :: k
        if (abs(z) <= 0.125_dp) then
            w = 1
            do k=16,2,-1
                w = 1+z*w/k
            end do
            w = z*w
        else
            w = exp(z)-1
        end if
    end function expm1_complex

    ! QuantLib v1.41 BatesEngine::addOnTerm, specialized to open quadrature
    ! nodes and reorganized with expm1 to avoid cancellation at small frequency.
    pure elemental function bates_log_factor(u,t,j,jumps) result(z)
        real(dp), intent(in) :: u,t
        integer, intent(in) :: j
        type(bates_jumps), intent(in) :: jumps
        complex(dp) :: z
        real(dp) :: a,eta,d2,compensation
        a = merge(1.0_dp,0.0_dp,j == 1)
        d2 = jumps%log_stddev**2
        eta = jumps%log_mean+0.5_dp*d2
        compensation = real(expm1_complex(cmplx(eta,0.0_dp,dp)),dp)
        z = jumps%intensity*t*(exp(a*eta)*expm1_complex(cmplx(-0.5_dp*d2*u*u, &
                               (jumps%log_mean+a*d2)*u,dp))-cmplx(0.0_dp,u*compensation,dp))
    end function bates_log_factor

    pure elemental logical function valid_double_exp(j,t) result(valid)
        type(bates_double_exp_jumps), intent(in) :: j
        real(dp), intent(in) :: t
        real(dp) :: count,tilted
        valid=.false.
        if (.not.all(ieee_is_finite([j%intensity,j%up_mean,j%down_mean,j%up_probability,t]))) return
        if (t<0.or.t>100.or.j%intensity<0.or.j%intensity>100) return
        if (j%up_mean<0.or.j%up_mean>=1.or.j%down_mean<0.or.j%down_mean>10) return
        if (j%up_probability<0.or.j%up_probability>1) return
        count=t*j%intensity
        if (count>80) return
        tilted=j%up_probability/(1-j%up_mean)+(1-j%up_probability)/(1+j%down_mean)
        valid=count*tilted<=300
    end function

    pure elemental logical function active_double_exp(j) result(flag)
        type(bates_double_exp_jumps), intent(in) :: j
        flag=j%intensity>0 .and. ((j%up_probability>0.and.j%up_mean>0).or. &
                                 (j%up_probability<1.and.j%down_mean>0))
    end function

    ! QuantLib v1.41 BatesDoubleExpEngine::addOnTerm (licenses/quantlib-bates.txt).
    ! Subtract M(a) and the drift in one expression for each direction.
    ! M(a)=1+a*(M(1)-1) at either a=0 (cash) or a=1 (stock).
    pure elemental function double_exp_factor(u,t,j,jumps) result(z)
        real(dp), intent(in) :: u,t
        integer, intent(in) :: j
        type(bates_double_exp_jumps), intent(in) :: jumps
        complex(dp) :: z,g,up,down
        real(dp) :: a,b,c,p
        a=merge(1._dp,0._dp,j==1)
        g=cmplx(a,u,dp)
        b=jumps%up_mean
        c=jumps%down_mean
        p=jumps%up_probability
        up=b*b*(g+a-1-a*g*b)/((1-g*b)*(1-a*b)*(1-b))
        down=c*c*(g+a-1+a*g*c)/((1+g*c)*(1+a*c)*(1+c))
        z=jumps%intensity*t*cmplx(0._dp,u,dp)*(p*up+(1-p)*down)
    end function

    pure elemental function poisson_black(side,forward,strike,discount,t,variance,jumps,tol) result(out)
        integer, intent(in) :: side
        real(dp), intent(in) :: forward,strike,discount,t,variance,tol
        type(bates_jumps), intent(in) :: jumps
        type(heston_result) :: out
        real(dp) :: count_mean,tilted,eta,comp,without,with,tail,log_fk,log_n,sd,d1,d2
        real(dp) :: a,b,f,k,term,total,scale,root2,w0,w1
        integer :: n
        out = heston_result(ieee_value(0.0_dp,ieee_quiet_nan),ieee_value(0.0_dp,ieee_quiet_nan),qf_no_convergence,0)
        count_mean = jumps%intensity*t
        eta = jumps%log_mean+0.5_dp*jumps%log_stddev**2
        tilted = count_mean*exp(eta)
        comp = count_mean*real(expm1_complex(cmplx(eta,0.0_dp,dp)),dp)
        scale = max(forward,strike)
        a = forward/scale
        b = strike/scale
        log_fk = log(forward/strike)-comp
        without = exp(-count_mean)
        with = exp(-tilted)
        total = 0
        root2 = sqrt(2.0_dp)
        do n=0,1023
            f = a*with
            k = b*without
            log_n = log_fk+n*eta
            sd = sqrt(variance+n*jumps%log_stddev**2)
            if (sd < 1.0e-140_dp) then
                term = max(0.0_dp,real(side,dp)*(f-k))
            else
                d1 = log_n/sd+0.5_dp*sd
                d2 = d1-sd
                if (side == qf_call) then
                    term = 0.5_dp*(f*erfc(-d1/root2)-k*erfc(-d2/root2))
                else
                    term = 0.5_dp*(k*erfc(d2/root2)-f*erfc(d1/root2))
                end if
            end if
            total = total+max(0.0_dp,term)
            w0 = without*count_mean/(n+1)
            w1 = with*tilted/(n+1)
            if (n+2 > max(count_mean,tilted)) then
                ! Weighted call tails use the stock-numeraire tilted mean.
                if (side == qf_call) then
                    tail = a*w1/(1-tilted/(n+2))
                else
                    tail = b*w0/(1-count_mean/(n+2))
                end if
                if (tail <= 0.25_dp*tol) then
                    out%price = discount*scale*min(merge(a,b,side == qf_call),total)
                    out%estimated_error = discount*scale*(tail+32*epsilon(1.0_dp))
                    out%status = qf_ok
                    return
                end if
            end if
            if (tilted > 0 .and. w1 < tiny(1.0_dp) .and. n+1 < tilted) return
            without = w0
            with = w1
        end do
    end function poisson_black

end module qf_heston
