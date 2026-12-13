"""Independent one-date Gaussian and multi-date deterministic-rate cash checks."""
import csv
from io import StringIO
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr, ndtri, roots_legendre
from scipy.stats import qmc

from check_cir_hw_compare import reference_match


def black(side, f, k, df, w):
    d = np.log(np.maximum(f, np.finfo(float).tiny)/k)/w+w/2
    return df*side*(f*ndtr(side*d)-k*ndtr(side*(d-w)))


def normal(order):
    z, w = roots_legendre(order)
    z *= 9
    w *= 9*np.exp(-z*z/2)/math.sqrt(2*math.pi)
    return z, w


def one_date(side, k, q, sig, p, day, t, cash, order=768):
    """Forward-measure joint normal and analytic post-dividend continuation."""
    d1, _ = reference_match(day, p)
    d2, vm = reference_match(t, p)
    a, rho = p[1], p[-1]

    def moments(u):
        def kern(x):
            return -math.expm1(-a*x)/a if a else x
        return kern(u), quad(kern, 0, u)[0], quad(lambda x: kern(x)**2, 0, u)[0]

    b, m1, m2 = moments(day)
    bn, n1, n2 = moments(t-day)
    et = math.sqrt(vm/moments(t)[2])
    tilt = .5*(et*b)**2
    vx = et**2*(-math.expm1(-2*a*day)/(2*a) if a else day)
    var = day*sig**2+et**2*m2+2*rho*sig*et*m1
    vn = (t-day)*sig**2+et**2*n2+2*rho*sig*et*n1
    z, w = normal(order)
    mx = math.log(100/d1)-q*day-.5*var
    if vx > 0:
        cov = (tilt+rho*sig*et*b)/math.sqrt(vx)
        rate = -tilt+math.sqrt(vx)*z[:, None]
        s = np.exp(mx+cov*z[:, None]+math.sqrt(max(0., var-cov**2))*z[None, :])
        bnd = d2/d1*np.exp(-.5*(vm-et**2*(m2+n2))-bn*rate)
        integral = lambda x: d1*(w@x@w)
    else:
        s = np.exp(mx+math.sqrt(var)*z)
        bnd = d2/d1
        integral = lambda x: d1*(x@w)
    after = np.maximum(s-cash, 0)
    e = black(side, after*np.exp(-q*(t-day))/bnd, k, bnd, math.sqrt(vn))
    return np.array([integral(e), integral(np.maximum(e, side*(s-k))),
                     integral(np.maximum(e, side*(after-k)))])


def flat_multi(side, k, t, sig, r, q, events, before):
    """Dense independent log-grid interpolation and composite normal integration."""
    z, w = normal(500)
    grid = np.r_[0., np.geomspace(.001, 3500., 7600)]
    prev = t
    v = np.maximum(side*(grid-k), 0.)
    e = v.copy()

    def roll(s, dt, f):
        sp = s*np.exp((r-q-.5*sig**2)*dt+sig*math.sqrt(dt)*z)
        return math.exp(-r*dt)*(np.interp(sp, grid, f)@w)

    for date, cash, exercise in reversed(events):
        after = np.maximum(grid-cash, 0)
        v = np.concatenate([roll(x[:, None], prev-date, v) for x in np.array_split(after, 32)])
        e = np.concatenate([roll(x[:, None], prev-date, e) for x in np.array_split(after, 32)])
        if exercise:
            v = np.maximum(v, side*((grid if before else after)-k))
        prev = date
    return np.array([roll(100., prev, e), roll(100., prev, v)])


def two_cash_qmc(p, t, vol, q, before_orders, strikes, reps=6):
    """Independent exact risk-neutral simulation through two cash dates.

    Exercise is permitted only at the second cash date, so analytic
    post-event continuation gives the exact decision on each path.
    """
    a, rho = p[1], p[-1]
    def b(h):
        return -math.expm1(-a*h)/a
    def j2(h):
        return quad(lambda u: b(u)**2,0,h)[0]
    eta=math.sqrt(reference_match(t,p)[1]/j2(t))
    def interval(i,j):
        h=j-i
        d0=reference_match(i,p)[0] if i else 1.
        d1=reference_match(j,p)[0]
        mu=math.log(d0/d1)+.5*eta**2*(j2(j)-j2(i))
        va=eta**2*j2(h)
        cb=eta*vol*rho*quad(b,0,h)[0]
        stat=np.array([[eta**2*b(2*h)/2, .5*(eta*b(h))**2, eta*vol*rho*b(h)],
                       [.5*(eta*b(h))**2, va, cb],
                       [eta*vol*rho*b(h), cb, vol**2*h]])
        return h,mu,stat
    a0,a1=.65,1.4
    h0,m0,c0=interval(0.,a0)
    h1,m1,c1=interval(a0,a1)
    h2,m2,c2=interval(a1,t)
    out=[]
    for seed in range(reps):
        z=ndtri(qmc.Sobol(6,scramble=True,seed=1720+seed).random_base2(18)).T
        x0,i0,w0=np.linalg.cholesky(c0)@z[:3]
        x1,i1,w1=np.linalg.cholesky(c1)@z[3:]
        i0=i0+m0
        i1=i1+m1+b(h1)*x0
        x1=x1+math.exp(-a*h1)*x0
        stock=np.maximum(0.,100*np.exp(i0+w0-(q+.5*vol**2)*h0)-8.)
        stock*=np.exp(i1+w1-(q+.5*vol**2)*h1)
        after=np.maximum(0.,stock-7.)
        disc=np.exp(-i0-i1)
        bond=np.exp(-m2-b(h2)*x1+.5*c2[1,1])
        sd=math.sqrt(c2[1,1]+2*c2[1,2]+c2[2,2])
        result=[]
        for before in before_orders:
            for side,k in strikes:
                e=black(side,after*np.exp(-q*h2)/bond,k,bond,sd)
                v=np.maximum(e,side*((stock if before else after)-k))
                result.append([np.mean(disc*e),np.mean(disc*v)])
        out.append(result)
    out=np.asarray(out)
    return out.mean(axis=0),out.std(axis=0,ddof=1)/math.sqrt(reps)


def run(exe, p, t, q, sig, decisions, cash, before, strikes, grid=(320,88,350), *, valid=True):
    df = reference_match(t, p)[0]
    head = [100,t,q,sig,*p,*grid,1,0,2,8675309,len(decisions),len(strikes)]
    setup = [head,*([decisions] if decisions else [])]
    opts = []
    if cash is not None:
        opts = ['--cash']
        setup += [[len(cash),int(before)],*cash]
    setup += [[side, k*df*math.exp(q*t)/100.] for side,k in strikes]
    inp = ''.join(' '.join(map(str,row))+'\n' for row in setup)
    proc = subprocess.run([exe,*opts],input=inp,text=True,capture_output=True,check=True,timeout=240)
    status = [s for s in proc.stdout.splitlines() if not s.startswith('#')]
    rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(StringIO('\n'.join(status)))]
    assert len(rows)==len(strikes)
    assert all((r['hw_status']==r['cir_status']==0)==valid for r in rows),proc.stdout
    return rows


def main(exe):
    p = (.025,.25,.04,.20,0.)
    t,day,vol = 7.,3.5,.22
    err = []
    for rho, cash, strikes in [
        (0.,12.,[(s,k) for k in (80.,100.,120.) for s in (1,-1)]),
        (.6,12.,[(1,100.),(-1,100.)]),
        (0.,70.,[(1,100.),(-1,100.)]),
    ]:
        model = (*p[:-1],rho)
        rows = [run(exe,model,t,0.,vol,[day],[(day,cash)],before,strikes) for before in (True,False)]
        for (side,k),pre,post in zip(strikes,*rows,strict=True):
            ref = one_date(side,k,0.,vol,model,day,t,cash)
            e, a, b = ref
            err.extend(abs(ref-[pre['hw_european'],pre['hw_bermudan'],post['hw_bermudan']]))
            assert pre['hw_european']==post['hw_european']
            assert pre['cir_european']==post['cir_european']
            for mod in ('hw','cir'):
                v1, v2 = pre[mod+'_bermudan'],post[mod+'_bermudan']
                assert -1.e-9 <= side*(v1-v2) <= cash*reference_match(day,model)[0]+1.e-9
            assert np.isnan(pre['hw_lsm_premium']) and np.isnan(pre['hw_se'])
            print(rho,cash,side,k,e,a-e,b-e,pre['cir_premium'],post['cir_premium'],flush=True)
        if cash==70.:
            df, _ = reference_match(t,model)
            d1, _ = reference_match(day,model)
            short = run(exe,model,day,0.,vol,[],None,True,[(-1,cash)])[0]
            # Hold the full-horizon Hull–White volatility fixed, even
            # when pricing the auxiliary short-dated shortfall put.
            a=model[1]
            second_moment=lambda end: quad(lambda u: (math.expm1(-a*u)/a)**2,0,end)[0]
            full_var=reference_match(t,model)[1]
            short_var=day*vol**2+full_var*second_moment(day)/second_moment(t)
            hw_short=float(black(-1,100/d1,cash,d1,math.sqrt(short_var)))
            for mod, floor in [('hw',hw_short),('cir',short['cir_european'])]:
                parity = rows[0][0][mod+'_european']-rows[0][1][mod+'_european']
                exact = 100-cash*d1+floor-100*df
                assert abs(parity-exact)<.012,(mod,parity,exact,floor)
                assert floor>2.
                print('floor correction',mod,floor,'parity residual',parity-exact,flush=True)
    assert max(err)<.0015,max(err)

    # Two cash events, one standalone exercise, and a coincident decision.
    # A deterministic flat rate forces the two engines to the same model.
    t,q,vol,r=2.,.015,.23,.04
    model=(r,.4,r,0.,0.)
    events=[(.65,8.,False),(1.0,0.,True),(1.4,7.,True)]
    strikes=[(1,100.),(-1,100.)]
    multi=[]
    for before in (True,False):
        rows=run(exe,model,t,q,vol,[1.,1.4],[(.65,8.),(1.4,7.)],before,strikes)
        for (side,k),row in zip(strikes,rows,strict=True):
            ref=flat_multi(side,k,t,vol,r,q,events,before)
            for mod in ('hw','cir'):
                others=[row[mod+'_european'],row[mod+'_bermudan']]
                multi.extend(abs(ref-others))
                assert max(abs(ref-others))<.012,(mod,side,before,ref,others)
            print('two cash',before,side,ref,row['hw_european'],row['hw_bermudan'],flush=True)
    stochastic=(*p[:-1],-.6)
    hw_means, hw_se=two_cash_qmc(stochastic,t,vol,q,(True,False),strikes)
    ix=0
    for before in (True,False):
        rows=run(exe,stochastic,t,q,vol,[1.4],[(.65,8.),(1.4,7.)],before,strikes)
        for (side,k),row in zip(strikes,rows,strict=True):
            got=[row['hw_european'],row['hw_bermudan']]
            print('two cash stochastic',before,side,hw_means[ix],hw_se[ix],got,flush=True)
            assert np.all(abs(hw_means[ix]-got)<.008+4*hw_se[ix])
            ix+=1
    plain = run(exe,p,2.,0.,.22,[],None,True,strikes)
    zero = run(exe,p,2.,0.,.22,[],[(1.,0.)],True,strikes)
    assert plain==zero
    cash_only=run(exe,p,2.,0.,.22,[],[(1.,12.)],True,strikes)
    assert all(row['cir_premium']==row['hw_premium']==0. for row in cash_only)
    run(exe,p,2.,0.,.22,[],[(2.,12.)],True,strikes,valid=False)
    run(exe,p,2.,0.,.22,list(np.arange(.2,1.9,.2)),[(.1,12.)],True,strikes,valid=False)
    print('Max one-date Hull-White error:',max(err),'max two-cash error:',max(multi))


if __name__=='__main__':
    main(str(Path(sys.argv[1]).resolve()))
