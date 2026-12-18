"""Does the skew of shocks depend on the level of VIX, in S&P 500 and VIX futures returns?

    python tools/level_skew.py spy_gspc_vix_indices.csv vx_panel.csv 6.2

- S&P 500 (^GSPC) and SPY: daily and Wednesday-to-Wednesday log returns divided
  by the VIX-implied volatility over the interval.
- VIX futures (monthly contracts of vx_panel.csv, 5-250 days to expiry):
  daily changes of log(F - c) (c the third argument) divided by the
  volatility of their maturity bucket; front (5-35 days), middle (36-119) and
  back (120-250) contracts, and the daily mean across contracts.
For each: skewness by VIX level at the start, with block-bootstrap standard
errors (20-day blocks), and NIG maximum-likelihood fits with
beta = alpha tanh(r0 + r1 ln(L/20)) and delta = exp(d0 + d1 ln(L/20)),
L = VIX clamped to [5, 100]: likelihood-ratio statistics for a
level-dependent scale (d1) and then, given it, a level-dependent skew (r1),
with the implied skewness at VIX 12, 20 and 40.
"""
import csv, sys, math, datetime as dt, collections
import numpy as np
from scipy import stats, optimize
D=dt.date.fromisoformat
rows=list(csv.DictReader(open(sys.argv[1])))
spx={};spy={};vix={}
for r in rows:
    d=D(r['Date'])
    for col,dd in (('GSPC',spx),('SPY',spy),('VIX',vix)):
        try: dd[d]=float(r[col])
        except: pass
edges=[0,13,16,20,25,30,40,200]
rng=np.random.default_rng(1)
def bucket_table(z,lev,lab,dates):
    print(f'   {lab}: skewness by VIX at the start (block-bootstrap se)')
    out=[]
    for lo,hi in zip(edges,edges[1:]):
        m=(lev>=lo)&(lev<hi); x=z[m]
        if m.sum()<30: continue
        sk=stats.skew(x)
        # block bootstrap over 20-day blocks of the bucket's members
        idx=np.where(m)[0]; blocks=[idx[i:i+20] for i in range(0,len(idx),20)]; bs=[]
        for _ in range(300):
            pick=np.concatenate([blocks[j] for j in rng.integers(0,len(blocks),len(blocks))]); bs.append(stats.skew(z[pick]))
        out.append(f'{lo}-{hi}: {sk:+.2f} ({np.std(bs):.2f}, n {m.sum()})')
    print('     '+'; '.join(out))
def level_nig(z,lev,lab):
    z=(z-z.mean())/z.std(); L=np.log(np.clip(lev,5,100)/20)
    # t = (log alpha, r0, r1, d0, d1): beta = alpha tanh(r0 + r1 L), delta = exp(d0 + d1 L)
    def nll(t,free):
        tt=np.zeros(5); tt[list(free)]=t
        al=np.exp(tt[0]); be=al*np.tanh(tt[1]+tt[2]*L); d=np.exp(tt[3]+tt[4]*L); g=np.sqrt(al*al-be*be)
        v=-np.sum(stats.norminvgauss.logpdf(z,al*d,be*d,loc=-d*be/g,scale=d))
        return v if np.isfinite(v) else 1e12
    def fit(free,start):
        best=None
        for k in range(3):
            st=np.array(start,float)+0.05*k
            r=optimize.minimize(nll,st,args=(free,),method='Nelder-Mead',options={'maxiter':40000,'xatol':1e-8,'fatol':1e-8})
            r=optimize.minimize(nll,r.x,args=(free,),method='Nelder-Mead',options={'maxiter':40000,'xatol':1e-8,'fatol':1e-8})
            if best is None or r.fun<best.fun: best=r
        return best
    f0=fit((0,1,3),[0.3,0,0.3])
    fs=fit((0,1,3,4),[f0.x[0],f0.x[1],f0.x[2],0])
    fb=fit((0,1,2,3,4),[fs.x[0],fs.x[1],0,fs.x[2],fs.x[3]])
    t=fb.x; al=np.exp(t[0]); sk=[]
    for v in (12,20,40):
        LL=math.log(v/20); be=al*np.tanh(t[1]+t[2]*LL); d=math.exp(t[3]+t[4]*LL); g=math.sqrt(al*al-be*be); sk.append(3*be/(al*math.sqrt(d*g)))
    print(f'   {lab}: LR scale varies {2*(f0.fun-fs.fun):.1f}; then skew varies {2*(fs.fun-fb.fun):.1f} (r1 {t[2]:+.3f}); skew at VIX 12/20/40 {sk[0]:+.2f}/{sk[1]:+.2f}/{sk[2]:+.2f}')
# ---- SPX / SPY daily returns standardized by VIX-implied daily vol
for name,px in (('S&P 500 (^GSPC) 1990-2026',spx),('SPY 1993-2026',spy)):
    ds=sorted(d for d in px if d in vix)
    r=[];lev=[];dd=[]
    for a,b in zip(ds,ds[1:]):
        if (b-a).days>5: continue
        r.append(math.log(px[b]/px[a])/(vix[a]/100/math.sqrt(252))); lev.append(vix[a]); dd.append(b)
    z=np.array(r); lev=np.array(lev)
    print(f'== {name}: daily log return / (VIX/sqrt 252), n {len(z)}; RMS {math.sqrt(np.mean(z*z)):.2f}, skew {stats.skew(z):+.2f}')
    bucket_table(z,lev,'standardized return',dd)
    level_nig(z,lev,'standardized return')
    # also weekly (Wed-Wed) returns standardized
    w=[d for d in ds if d.weekday()==2]; r=[];lv=[]
    for a,b in zip(w,w[1:]):
        if (b-a).days!=7: continue
        r.append(math.log(px[b]/px[a])/(vix[a]/100*math.sqrt(7/365))); lv.append(vix[a])
    z=np.array(r); lv=np.array(lv)
    print(f'   weekly, n {len(z)}: skew {stats.skew(z):+.2f}')
    bucket_table(z,lv,'weekly standardized return',None)
    level_nig(z,lv,'weekly standardized return')
# ---- VIX futures
px=collections.defaultdict(dict)
for r in csv.DictReader(open(sys.argv[2])):
    if r['monthly']!='1': continue
    t,T=D(r['date']),D(r['expiry'])
    if t<T: px[T][t]=float(r['price'])
C=float(sys.argv[3])
recs=[]
for T,s in px.items():
    ds=sorted(s)
    for a,b in zip(ds,ds[1:]):
        if (b-a).days>5: continue
        tau=(T-a).days
        if tau<5 or tau>250 or min(s[a],s[b])<=C or a not in vix: continue
        recs.append((b,tau,math.log((s[b]-C)/(s[a]-C)),vix[a],s[a]))
fe=[5,8,15,22,29,36,50,64,85,106,127,155,183,251]
var={}
for lo,hi in zip(fe,fe[1:]): var[(lo,hi)]=np.mean([r[2]**2 for r in recs if lo<=r[1]<hi])
z=np.array([r[2]/math.sqrt(next(v for (lo,hi),v in var.items() if lo<=r[1]<hi)) for r in recs])
dates=np.array([r[0].toordinal() for r in recs]); vl=np.array([r[3] for r in recs]); fl=np.array([r[4] for r in recs]); taus=np.array([r[1] for r in recs])
print(f'== VIX futures (monthly, 5-250 days), daily d log(F - {C}) / maturity vol, {len(z)} contract-days; skew {stats.skew(z):+.2f}')
bucket_table(z,vl,'all contracts, by spot VIX',None)
for lo,hi,lab in ((5,36,'front (5-35 days)'),(36,120,'middle (36-119 days)'),(120,251,'back (120-250 days)')):
    m=(taus>=lo)&(taus<hi)
    bucket_table(z[m],vl[m],lab+', by spot VIX',None)
    level_nig(z[m],vl[m],lab)
# pooled daily cross-sectional mean
ud=np.unique(dates); zz=np.array([z[dates==d].mean() for d in ud]); lv=np.array([vl[dates==d][0] for d in ud])
bucket_table(zz,lv,'daily mean across contracts',None)
level_nig(zz,lv,'daily mean across contracts')
