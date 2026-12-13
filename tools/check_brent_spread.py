#!/usr/bin/env python3
"""Compare the BRM workflow to QuantLib 1.44 and independent SciPy references."""
import argparse
import csv
import io
import itertools
import json
import math
import subprocess
from pathlib import Path
import numpy as np
import QuantLib as ql
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import ndtr

HEADER = ('asof,fixing,premium,payment,near_month,next_month,near_price,next_price,rate\n'
          '2026-12-09,2026-12-29,2026-12-10,2026-12-31,2027-02,2027-03,72.30,72.65,0.04\n'
          'side,strike,bid,ask\n')
F, T, DF = -.35, 20/365, math.exp(-.04*21/365)


def price(cp, f, k, sd, df):
    z = (f-k)/sd
    return df*(sd*np.exp(-z*z/2)/math.sqrt(2*math.pi)+cp*(f-k)*ndtr(cp*z))


def fixture(conflict):
    lines = []
    for k, cp in itertools.product((-.95,-.75,-.55,-.35,-.15,.05,.25),(1,-1)):
        val = price(cp,F,k,1.8*math.sqrt(T),DF)
        lo = max(0.,math.floor(100*(val-.004))/100)
        hi = math.ceil(100*(val+.004))/100
        if conflict and k==F and cp==1:
            lo,hi = lo+.08,hi+.08
        lines.append(f"{'C' if cp==1 else 'P'},{k:.2f},{lo:.2f},{hi:.2f}\n")
    return HEADER+''.join(lines)


def verify_prices(exe):
    rows = []
    for cp,f,k,t,vol,df in itertools.product(
            (-1,1),(-3.,-.35,0.,.45,4.),(-3.,-.35,0.,.45,4.),
            (1/365,20/365,.5,2.),(.14,.7,1.8,6.),(.923,1.007)):
        q = ql.bachelierBlackFormula(ql.Option.Call if cp==1 else ql.Option.Put,k,f,vol*math.sqrt(t),df)
        rows.append([cp,f,k,t,df,vol,max(q,df*max(0.,cp*(f-k)))])
    def solve(rows):
        data = ''.join(' '.join(map(str,r))+'\n' for r in rows)
        return np.loadtxt(io.StringIO(subprocess.run(
            [exe],input=data,check=True,capture_output=True,text=True).stdout))
    a = solve(rows)
    cp,f,k,t,df,vol,q = np.array(rows).T
    z = (f-k)/(vol*np.sqrt(t))
    dens = np.exp(-z*z/2)/math.sqrt(2*math.pi)
    vega = df*np.sqrt(t)*dens
    assert len(a)==len(rows) and np.all(a[:,0]==0)
    pe = float(max(abs(a[:,2]-q)))
    assert pe<2.e-13
    assert max(abs(a[:,3]-df*cp*ndtr(cp*z)))<2.e-14
    assert max(abs(a[:,4]-df*dens/(vol*np.sqrt(t))))<2.e-14
    assert max(abs(a[:,5]-vega))<2.e-14
    usable = (vega>1.e-5) & (q-df*np.maximum(0.,cp*(f-k))>1.e-10)
    assert np.all(a[usable,1]==0)
    ve = float(max(abs(a[usable,6]-vol[usable])))
    assert ve<1.e-9
    tails = []
    for z in (0.,.5,4.,9.,13.,21.,35.):
        v = (math.exp(-z*z/2)/math.sqrt(2*math.pi)*
             quad(lambda u:u*math.exp(-z*u-u*u/2),0,np.inf,epsabs=2.e-15,epsrel=5.e-13)[0])
        tails.append([1,0,z,1,1,1,v])
    result = solve(tails)
    re = float(max(abs(result[:,2]/np.array(tails)[:,6]-1)))
    assert re<2.e-11 and max(abs(result[:,6]-1))<2.e-13
    return dict(quantlib=ql.__version__,prices=len(a),max_price_error=pe,iv_rows=int(usable.sum()),
                max_iv_error=ve,tail_rows=len(tails),max_relative_tail_error=re)


def verify_panel(exe, path, conflict):
    assert path.read_text()==fixture(conflict)
    data = subprocess.run([exe,str(path)],text=True,capture_output=True,check=True).stdout.splitlines()
    fit = next(csv.DictReader(data[:2]))
    rows = list(csv.DictReader(data[2:]))
    assert len(rows)==int(fit['valid_rows'])==14
    vol = float(fit['vol_at_fit'])
    spread = float(fit['spread'])
    cp = np.array([1 if row['side']=='C' else -1 for row in rows])
    k,bid,ask = np.array([[float(r[x]) for x in ('strike','bid','ask')] for r in rows]).T
    def prem(x):
        return price(cp,spread,k,x*math.sqrt(T),DF)
    def gap(x):
        p=prem(x)
        return max(0.,float(max(bid-p)),float(max(p-ask)))
    actual = np.array([float(r['fit_premium']) for r in rows])
    assert max(abs(actual-prem(vol)))<1.e-13
    pv = np.array([float(r['fit_pv_contract']) for r in rows])
    assert max(abs(pv-actual*1000*math.exp(-.04/365)))<2.e-10
    assert all(float(r['delta_near'])==-float(r['delta_next']) for r in rows)
    w = float(fit['widen_each_side'])
    assert abs(w-gap(vol))<2.e-13
    lo,hi = float(fit['vol_lo']),float(fit['vol_hi'])
    if conflict:
        assert fit['fit_status']=='outside_bounds' and math.isnan(lo) and math.isnan(hi)
        oracle=minimize_scalar(gap,bounds=(.1,6.),method='bounded',options={'xatol':1.e-13})
        assert abs(oracle.fun-w)<5.e-9,(oracle.fun,w,oracle.x,vol)
    else:
        assert fit['fit_status']=='ok' and w==0 and lo<1.8<hi
    return dict(rows=len(rows),status=fit['fit_status'],common_band=None if conflict else [lo,hi],
                vol_at_fit=vol,widen_each_side=w,usd_per_contract_widen=float(fit['usd_per_contract_widen']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cli')
    p.add_argument('driver')
    p.add_argument('--output',type=Path,default=Path('benchmarks/brent_spread.json'))
    a=p.parse_args()
    report=verify_prices(str(Path(a.driver).resolve()))
    for conflict in (False,True):
        name='brent_brm_conflict_synthetic.csv' if conflict else 'brent_brm_synthetic.csv'
        report['conflict' if conflict else 'common_band']=verify_panel(
            str(Path(a.cli).resolve()),Path('fixtures',name),conflict)
    a.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
