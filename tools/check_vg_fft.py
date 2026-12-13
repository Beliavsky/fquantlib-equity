#!/usr/bin/env python3
"""Generate independent checks and matched-tolerance strip timings (QuantLib 1.44, SciPy)."""
import argparse
import json
import math
import statistics
import subprocess
from pathlib import Path

import numpy as np
import QuantLib as ql
from scipy.integrate import quad_vec
from scipy.special import gammainc, gammaln, ndtr

ORDINARY = (.25, .2, -.15)
HEAVY = (.40, 1.5, .25)
WING = (.35, .45, -.35)


def run(exe, side, strikes, t, model, method, control, n=0, reps=1, spot=100., r=.04, q=.015):
    df, qdf = math.exp(-r*t), math.exp(-q*t)
    header = [len(strikes), reps, method, n, spot, t, df, qdf, *model, control]
    data = " ".join(map(str, header)) + "\n" + "".join(f"{a} {b:.17g}\n" for a, b in zip(side, strikes))
    result = subprocess.run([exe], input=data, text=True, capture_output=True, check=True)
    meta, *rows = result.stdout.splitlines()
    _, route, transforms, sec = meta.split()
    rows = np.array([list(map(float, row.split())) for row in rows])
    return int(route), int(transforms), float(sec), rows


def oracle(side, strikes, t, model, s=100., r=.04, q=.015):
    """Two tilted gamma clocks, integrated over log time-change."""
    sigma, nu, theta = model
    rate = 1 - nu*(theta + sigma*sigma/2)
    a = t/nu
    shift = np.log(s/strikes) + (r-q+math.log(rate)/nu)*t
    # The extreme left tail is deterministic to double precision. Account for
    # its analytic Gamma mass explicitly for short/small-shape expiries.
    low, high = -650., math.log(max(1., nu*(a+50*math.sqrt(a)+80)/min(1., rate)))
    point = np.log(np.maximum(1.e-270, (shift/sigma)**2))
    points = np.unique(np.r_[np.linspace(low, high, 100), point.clip(low, high)])
    es = []
    for tilted_rate, drift in [(1/nu, theta), (rate/nu, theta+sigma*sigma)]:
        mass = gammainc(a, tilted_rate*math.exp(low))*(side*shift > 0)
        constant = a*math.log(tilted_rate)-gammaln(a)

        def integrand(y):
            g = math.exp(y)
            return math.exp(constant+a*y-tilted_rate*g)*ndtr(side*(shift+drift*g)/(sigma*math.sqrt(g)))

        val, _ = quad_vec(integrand, low, high, points=points, epsabs=3.e-12, epsrel=3.e-12)
        es.append(val+mass)
    return side*(s*math.exp(-q*t)*es[1]-strikes*math.exp(-r*t)*es[0])


def ql_fixed(side, strikes, days, model, spacing, n):
    ref = ql.Date(1, 1, 2026)
    ql.Settings.instance().evaluationDate = ref
    dc = ql.Actual365Fixed()
    r, q, t = .04, .015, days/365.
    spot = math.exp(-(r-q)*t)  # Unit forward aligns absolute QL and normalized native grids.
    process = ql.VarianceGammaProcess(
        ql.QuoteHandle(ql.SimpleQuote(spot)),
        ql.YieldTermStructureHandle(ql.FlatForward(ref, q, dc)),
        ql.YieldTermStructureHandle(ql.FlatForward(ref, r, dc)), *model)
    engine = ql.FFTVarianceGammaEngine(process, spacing)
    ex = ql.EuropeanExercise(ref + days)

    def option(cp, strike):
        return ql.VanillaOption(ql.PlainVanillaPayoff(int(cp), float(strike)), ex)

    options = [option(cp, k) for cp,k in zip(side,strikes)]
    # QuantLib chooses n from the largest strike. This unused call forces n.
    dummy_k = math.exp(.375*n*spacing) - spacing
    dummy = option(1, dummy_k)
    assert 2*(math.log(dummy_k) + spacing)/spacing > n//2
    assert 2*(math.log(dummy_k) + spacing)/spacing < n
    engine.precalculate(options + [dummy])
    for opt in options:
        opt.setPricingEngine(engine)
    return spot, np.array([o.NPV() for o in options])


def dual_strikes(strikes):
    return np.tile([1,-1], len(strikes)), np.repeat(strikes, 2)


def checked(rows):
    assert np.all(rows[:,0] == 0), rows
    return rows[:,1]


def check(exe, reps):
    side,k = dual_strikes(np.r_[np.linspace(.685,1.423,37), 1.])
    offsets = []
    for days,model in [(30,ORDINARY),(365,ORDINARY),(730,WING)]:
        for n,ds in [(4096,.004),(8192,.004),(16384,.002)]:
            s,ref = ql_fixed(side,k,days,model,ds,n)
            _,_,_,native = run(exe,side,k,days/365,model,2,ds,n=n,spot=s)
            offsets.extend(abs(checked(native)-ref))
    assert max(offsets)<3.e-10, max(offsets)

    side,k = dual_strikes(np.array([60.,80.,95.,99.99,100.,101.,105.,120.,140.]))
    independent = []
    for days,model in [(1,ORDINARY),(7,ORDINARY),(30,ORDINARY),(365,ORDINARY),(730,WING),(365,HEAVY)]:
        t=days/365
        ref=oracle(side,k,t,model)
        _,_,_,quad=run(exe,side,k,t,model,1,1.e-7)
        route,nn,_,guard=run(exe,side,k,t,model,0,.01)
        err=abs(checked(guard)-ref)
        qerr=abs(checked(quad)-ref)
        assert max(err)<.01 and max(qerr)<2.e-7
        independent.append(dict(days=days, model=model, rows=len(side), route=route, fft_transforms=nn,
                                fft_guarded_error=float(max(err)), quadrature_error=float(max(qerr))))
    # Published experimental engine can return finite nonsense on an illegal moment.
    ss,ks=dual_strikes(np.array([.8,1.,1.2]))
    s_bad,bad=ql_fixed(ss,ks,365,HEAVY,.001,16384)
    true=oracle(ss,ks,1,HEAVY,s=s_bad)
    assert max(abs(bad-true))>.1
    unsafe=dict(d1=.505,d2_25=-.45125,unit_forward_strike=float(ks[2]),
                quantlib_call=float(bad[2]),oracle_call=float(true[2]))

    metrics=[]
    for days,model in [(1,ORDINARY),(30,ORDINARY),(365,ORDINARY),(730,WING),(365,HEAVY)]:
        t=days/365
        for count in (10,42,202,802):
            side,k=dual_strikes(np.linspace(65.,145.,count//2))
            _,_,_,tight=run(exe,side,k,t,model,1,1.e-7)
            ref=checked(tight)
            for tol in (.01,.001):
                methods={}
                for label,method,control,n in [('guarded',0,tol,0),('quadrature',1,tol,0),
                                                ('fixed_raw_grid',2,.002,16384)]:
                    if method==2 and model==HEAVY:
                        continue
                    times=[]
                    for _ in range(3):
                        route,nn,sec,rows=run(exe,side,k,t,model,method,control,n=n,reps=reps)
                        times.append(sec)
                    err=float(max(abs(checked(rows)-ref)))
                    if method!=2:
                        assert err<=tol,(days,count,tol,label,err)
                    par=(math.exp(-.015*t)*100-np.exp(-.04*t)*k[::2])
                    assert np.max(abs(rows[::2,1]-rows[1::2,1]-par))<1.e-11
                    methods[label]=dict(ms=1000*statistics.median(times),max_error=err,
                                        within_budget=err<=tol,route=route,transforms=nn)
                metrics.append(dict(days=days,model=model,contracts=count,tolerance=tol,methods=methods))
    # Reproducible randomized panel, checking only where the proposed FFT is accepted.
    rng=np.random.default_rng(403)
    routes={}
    accepted_errors=[]
    for _ in range(240):
        t=10**rng.uniform(-2.7,1)
        s=rng.uniform(10,180)
        model=(rng.uniform(.085,.7),rng.uniform(.04,1.4),rng.uniform(-.6,.25))
        sigma,nu,theta=model
        if 1-nu*(theta+.5*sigma**2)<.05:
            continue
        ss,ks=dual_strikes(s*np.exp(rng.uniform(-.35,.35,15)))
        route,_,_,trial=run(exe,ss,ks,t,model,0,.01,spot=s)
        routes[route]=routes.get(route,0)+1
        if route==0:
            _,_,_,ref=run(exe,ss,ks,t,model,1,1.e-7,spot=s)
            err=float(max(abs(checked(trial)-checked(ref))))
            assert err<=.01
            accepted_errors.append(err)
    stress=dict(route_counts=routes,checked=len(accepted_errors),
                max_accepted_error=max(accepted_errors))
    return dict(quantlib_version=ql.__version__,same_grid_rows=len(offsets),same_grid_max=float(max(offsets)),
                independently_integrated=independent,unsafe_upstream_moment=unsafe,stress=stress,
                timer="median of 3 native CPU times per batch; includes fallbacks; excludes IO",timings=metrics)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',help='path to built vg_fft_strip executable')
    p.add_argument('--reps',type=int,default=12)
    p.add_argument('--output',type=Path,default=Path('benchmarks/vg_fft.json'))
    a=p.parse_args()
    result=check(str(Path(a.exe).resolve()),a.reps)
    a.output.write_text(json.dumps(result,indent=2)+'\n')
    print('same-grid rows:',result['same_grid_rows'],'max:',result['same_grid_max'])
    print('independent panels:',result['independently_integrated'])
    print('illegal moment case:',result['unsafe_upstream_moment'])
    print('stress:',result['stress'])
    for row in result['timings']:
        if row['tolerance']==.01:
            methods=row['methods']
            print(row['days'],row['contracts'],row['model'],
                  [(key,round(v['ms'],4),v['route'],v['max_error']) for key,v in methods.items()])
