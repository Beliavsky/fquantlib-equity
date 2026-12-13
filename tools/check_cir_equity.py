"""Independent checks: affine Fourier, Gaussian integration, sparse CN, and QuantLib bonds/BS."""
import cmath
import csv
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import RectBivariateSpline
from scipy.special import ndtr
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import splu
import QuantLib as ql

S0 = 100.
BASIC = (.03, 1.1, .055, .16, 0.)
LOW = (.006, .65, .02, .24, 0.)  # Feller condition fails.
FINE = (448, 112, 420)
COARSE = (256, 64, 240)


def cir_transform(t, p, lam=1., r=None):
    """Laplace transform of the integrated CIR rate, not its terminal rate."""
    r0, kappa, theta, eta, _ = p
    r = r0 if r is None else r
    if eta == 0:
        b = -np.expm1(-kappa*t)/kappa if kappa else t
        return np.exp(-lam*(theta*t+(r-theta)*b))
    g = cmath.sqrt(kappa*kappa+2*eta*eta*lam)
    # Exact unit transform also avoids the removable zero/zero at k=lambda=0.
    if lam == 0:
        return np.ones_like(r)
    ex = cmath.exp(-g*t)
    den = (g+kappa)*(1-ex)+2*g*ex
    b = 2*lam*(1-ex)/den
    a = 2*kappa*theta/(eta*eta)*(cmath.log(2*g/den)+(kappa-g)*t/2)
    return np.exp(a-b*r)


def european(t, q, v, p, side, k):
    df = float(np.real(cir_transform(t,p)))
    prepaid = S0*math.exp(-q*t)
    probs = []
    for tilt, mass in ((0,df),(1,prepaid)):
        def integ(u):
            z = tilt+1j*u
            f = cmath.exp(z*math.log(S0)-1j*u*math.log(k)-z*q*t+.5*v*v*t*z*(z-1))
            return (f*cir_transform(t,p,1-z)).imag/(u*mass)
        probs.append(.5+quad(integ, 0, 120/(v*math.sqrt(t)), epsabs=8e-12, limit=300)[0]/math.pi)
    call = prepaid*probs[1]-k*df*probs[0]
    return call if side == 1 else call-prepaid+k*df


def ql_bond(t, p):
    r0,k,theta,eta,_ = p
    return ql.CoxIngersollRoss(r0,theta,k,eta).discount(t)


def black(side, s, k, d, tau, q, vol):
    if s <= 0:
        return d*k if side == -1 else 0.
    f = s*math.exp(-q*tau)/d
    st = vol*math.sqrt(tau)
    d1 = math.log(f/k)/st+st/2
    return d*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-st)))


def deterministic_bermudan(t, q, v, p, side, k, when, cash, pre):
    b1, b2 = float(cir_transform(when,p)), float(cir_transform(t,p))
    def integrand(z):
        s1 = S0*math.exp(-math.log(b1)-q*when-.5*v*v*when+v*math.sqrt(when)*z)
        after = max(0.,s1-cash)
        intrinsic = max(0.,side*((s1 if pre else after)-k))
        continuation = black(side,after,k,b2/b1,t-when,q,v)
        return max(intrinsic,continuation)*math.exp(-z*z/2)/math.sqrt(2*math.pi)
    return b1*quad(integrand,-12,12,epsabs=1e-11,limit=300)[0]


def american_reference(t, q, v, p, side, k):
    date = ql.Date(6,12,2026)
    ql.Settings.instance().evaluationDate = date
    dc = ql.Actual365Fixed()
    spot = ql.QuoteHandle(ql.SimpleQuote(S0))
    rf = ql.YieldTermStructureHandle(ql.FlatForward(date,p[0],dc))
    dy = ql.YieldTermStructureHandle(ql.FlatForward(date,q,dc))
    vol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(date,ql.NullCalendar(),v,dc))
    process = ql.BlackScholesMertonProcess(spot,dy,rf,vol)
    option = ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.AmericanExercise(date,date+round(365*t)))
    option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process,800,900,2))
    return option.NPV()


def sparse_reference(t, q, v, p, side, k, exercise, n=300, m=105, nt=200, cash_event=None, pre=True):
    """Independent unsplit sparse Crank-Nicolson on a distinct tensor grid."""
    r0,kap,theta,eta,rho = p
    # Uniform log stock on an asymmetric domain not pinned to the input spot.
    x = np.linspace(-2.35,2.05,n+1)+math.log(S0)
    u = np.linspace(0,1,m+1)
    r = .72*(.22*u+.78*u*u)
    s = np.exp(x)
    nx, nr = len(x), len(r)
    dx = x[1]-x[0]
    dim = nx*nr
    rows, cols, data = [], [], []
    for j,rj in enumerate(r):
        mu = rj-q-.5*v*v
        lr = .5*v*v/dx**2 + np.array([-1,1])*mu/(2*dx)
        drift = kap*(theta-rj)
        if j == 0:
            rr = [(j+1,drift/(r[1]-r[0]))]
            dy = []
        elif j == nr-1:
            rr = [(j-1,-drift/(r[-1]-r[-2]))]
            dy = []
        else:
            a,b = rj-r[j-1],r[j+1]-rj
            dy = [(j-1,-b/(a*(a+b))),(j,(b-a)/(a*b)),(j+1,a/(b*(a+b)))]
            rr = [(j-1,eta**2*rj/(a*(a+b))+drift*dy[0][1]),
                  (j+1,eta**2*rj/(b*(a+b))+drift*dy[2][1])]
        for i in range(1,nx-1):
            row = j*nx+i
            cr = [(row-1,lr[0]),(row+1,lr[1]),(row,-sum(lr)-sum(y for _,y in rr)-rj)]
            cr.extend((a*nx+i,b) for a,b in rr)
            for a,b in dy:
                w = rho*v*eta*math.sqrt(rj)*b/(2*dx)
                cr.extend(((a*nx+i-1,-w),(a*nx+i+1,w)))
            for col,val in cr:
                rows.append(row)
                cols.append(col)
                data.append(val)
    A = coo_matrix((data,(rows,cols)),shape=(dim,dim)).tocsc()
    I = eye(dim,format="csc")
    obstacles = np.broadcast_to(np.maximum(0.,side*(s-k)),(nr,nx))
    values = obstacles.copy()
    # Cell-average payoff via independent Gauss-Legendre integration.
    g,w = np.polynomial.legendre.leggauss(20)
    values[:,1:-1] = .5*np.maximum(0.,side*(np.exp(x[1:-1,None]+.5*dx*g)-k))@w
    flat = values.copy().reshape(-1)
    # Time refinements use one matrix solve of the full 2-D generator per step.
    def segment(old,new,first):
        nonlocal flat
        count = max(1,round((old-new)*nt/t))
        dt = (old-new)/count
        cn = splu(I-.5*dt*A)
        right = I+.5*dt*A
        be = cn if first else None

        def step(now, mat, source):
            due = [e for e in exercise if e>now+1e-12]
            next_date = min(due,default=t)
            d = np.real(cir_transform(t-now,p,r=r))
            if side == -1:
                low = np.maximum(0.,k*np.real(cir_transform(max(0,next_date-now),p,r=r))
                                 -s[0]*math.exp(-q*max(0,next_date-now)))
                high = 0
            else:
                low = 0
                adj = 0
                if cash_event is not None and cash_event[0] > now+1e-12:
                    tc, amount = cash_event
                    adj = amount*np.real(cir_transform(tc-now,p,r=r))*math.exp(-q*(t-tc))
                high = np.maximum(0.,s[-1]*math.exp(-q*(t-now))-k*d-adj)
                tau = max(0,next_date-now)
                next_adj = 0
                if cash_event is not None and now+1e-12 < cash_event[0] < next_date:
                    tc, amount = cash_event
                    next_adj = amount*np.real(cir_transform(tc-now,p,r=r))*math.exp(-q*(next_date-tc))
                high = np.maximum(high,s[-1]*math.exp(-q*tau)-k*np.real(cir_transform(tau,p,r=r))-next_adj)
            rhs=source.copy().reshape(nr,nx)
            rhs[:,0],rhs[:,-1] = low,high
            return mat.solve(rhs.ravel())

        for i in range(1,count+1):
            now = old-i*dt
            if i==1 and first:
                flat=step(now+.5*dt,be,flat)
                flat=step(now,be,flat)
            else:
                flat=step(now,cn,right@flat)
    a=t
    times = set(exercise) | {0.}
    if cash_event is not None:
        times.add(cash_event[0])
    for b in sorted(times,reverse=True):
        if a>b:
            segment(a,b,a==t)
        if cash_event is not None and b==cash_event[0]:
            if b in exercise and not pre:
                flat=np.maximum(flat,obstacles.ravel())
            f=flat.reshape(nr,nx)
            adjusted = np.maximum(s-cash_event[1],0)
            after_decision = min((d for d in exercise if d > b), default=t)
            if b in exercise and not pre:
                after_decision=b
            zero = (k*np.real(cir_transform(after_decision-b,p,r=r))) if side == -1 else np.zeros(nr)
            f = np.array([np.interp(adjusted,np.r_[0.,s],np.r_[z,row]) for z,row in zip(zero,f,strict=True)])
            flat=f.ravel()
            if b in exercise and pre:
                flat=np.maximum(flat,obstacles.ravel())
        elif b in exercise:
            flat=np.maximum(flat,obstacles.ravel())
        a=b
    return float(RectBivariateSpline(r,x,flat.reshape(nr,nx))(r0,math.log(S0))[0,0])


def native(exe,t,q,v,p,contracts,grid,exercise=(),cash=(),pre=True,american=False):
    rows=[[S0,t,q,v,*p,*grid,len(exercise),len(cash),int(american),int(pre),len(contracts)]]
    if exercise:
        rows.append(exercise)
    rows.extend(cash)
    rows.extend(contracts)
    body="".join(" ".join(map(str,row))+"\n" for row in rows)
    x=subprocess.run([exe],input=body,text=True,capture_output=True,check=True,timeout=240)
    first,*lines=x.stdout.splitlines()
    df=float(first.split("=")[1])
    vals=list(csv.DictReader(lines))
    assert len(vals)==len(contracts) and all(int(z["status"])==0 for z in vals),x.stdout
    return df,[float(z["price"]) for z in vals]


def main():
    if len(sys.argv)!=2:
        raise SystemExit("usage: python check_cir_equity.py CIR_EQUITY_EXECUTABLE")
    exe=str(Path(sys.argv[1]).resolve())
    w=csv.writer(sys.stdout,lineterminator="\n")
    w.writerow(("case","side","strike","rho","coarse","fine","ref","fine_error","grid_move"))
    t,q,v=2.,.025,.22
    contracts=[(s,k) for k in (85,100,115) for s in (-1,1)]

    def record(name,p,contracts,ref,exercise=(),cash=(),pre=True,american=False,limit=.004):
        bond, a=native(exe,t,q,v,p,contracts,COARSE,exercise,cash,pre,american)
        _, b=native(exe,t,q,v,p,contracts,FINE,exercise,cash,pre,american)
        assert abs(bond-cir_transform(t,p)) < 4e-13
        for (s,k),x,y,z in zip(contracts,a,b,ref,strict=True):
            w.writerow((name,s,k,p[-1],*(f"{d:.9f}" for d in (x,y,z,y-z,y-x))))
            sys.stdout.flush()
            assert abs(y-z)<limit,(name,s,k,y,z)

    assert ql.__version__=="1.41"
    assert abs(ql_bond(t,BASIC)-cir_transform(t,BASIC))<3e-14
    for label,p in (("independent_rate",BASIC),("non_feller",LOW)):
        record(label,p,contracts,[european(t,q,v,p,s,k) for s,k in contracts],limit=.003)
    p=(.03,1.1,.055,0.,0.)
    for pre in (True,False):
        record("cash_exercise_"+("pre" if pre else "post"),p,[(1,100),(-1,100)],
               [deterministic_bermudan(t,q,v,p,s,100.,1.,10.,pre) for s in (1,-1)],
               exercise=(1.,),cash=((1.,10.),),pre=pre,limit=.008)
    p=(.04,1.1,.04,0.,0.)
    record("american_flat",p,[(1,100),(-1,100)],
           [american_reference(t,q,v,p,s,100.) for s in (1,-1)],american=True,limit=.014)
    for rho in (-.6,.6):
        p=(*BASIC[:-1],rho)
        ex=(1.,)
        k=100
        record("signed_european",p,[(1,k)],[sparse_reference(t,q,v,p,1,k,())],limit=.012)
        record("signed_bermudan",p,[(-1,k)],[sparse_reference(t,q,v,p,-1,k,ex)],exercise=ex,limit=.012)
    p=(*BASIC[:-1],.6)
    for pre in (True,False):
        ex,cash=(1.,),(1.,10.)
        ref=sparse_reference(t,q,v,p,1,100,ex,cash_event=cash,pre=pre)
        record("stochastic_cash_"+("pre" if pre else "post"),p,[(1,100)],[ref],
               exercise=ex,cash=(cash,),pre=pre,limit=.012)
    t,q,v=1/365,.02,.20
    short=[(s,k) for k in (98,100,102) for s in (-1,1)]
    record("one_day",BASIC,short,[european(t,q,v,BASIC,s,k) for s,k in short],limit=.002)


if __name__=="__main__":
    main()
