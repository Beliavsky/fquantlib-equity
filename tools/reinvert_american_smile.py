"""Replay American B/A inversions under explicit spot and financing stresses.

Native Fortran pricer does all endpoint inversions and repricing. This
stdlib-only driver retains aggregate results, not vendor quote rows.
"""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from dataclasses import dataclass
from io import StringIO
from itertools import product
import math
import os
from pathlib import Path
import statistics
import subprocess

MODELS = ('spot_jump', 'escrowed')
FIELDS = ('model','spot_shift','rate_shift_bp','spot','rate','forward','both_quoted','price_pairs',
          'baseline_pairs','available_baseline_pairs','compatible_baseline_pairs','compatible_all',
          'missing_baseline_pairs','worst_baseline_residual','median_baseline_residual',
          'worst_all_residual','widest_covered_forward_low','widest_covered_forward_high',
          'forward_coverage','black_overlap','black_disjoint','black_one_side','black_no_band')


@dataclass
class Chain:
    spot: float
    expiry: float
    rate: float
    yield_: float
    forward: float
    nx: int
    nt: int
    cash: list
    quotes: list

    @classmethod
    def read(cls,path):
        records=Path(path).read_text(encoding='utf-8-sig').splitlines()
        s,t,r,q,f,nx,nt,nd,n=map(float,records[0].split())
        if any(x!=int(x) for x in (nx,nt,nd,n)) or not 0<=nd<=256 or not 1<=n<=4096:
            raise ValueError('invalid grid/event/strike counts')
        nd,n=int(nd),int(n)
        if len(records)!=1+nd+n:
            raise ValueError('unexpected number of input lines')
        cash=[tuple(map(float,row.split())) for row in records[1:1+nd]]
        quotes=[tuple(map(float,row.split())) for row in records[1+nd:]]
        if any(len(row)!=2 for row in cash) or any(len(row)!=5 for row in quotes):
            raise ValueError('invalid cash or quote row width')
        if any(not math.isfinite(v) for v in (s,t,r,q,f)) or min(s,t,f)<=0:
            raise ValueError('invalid market')
        if any(not all(map(math.isfinite, row)) for row in cash+quotes):
            raise ValueError('invalid market data')
        return cls(s,t,r,q,f,int(nx),int(nt),cash,quotes)

    def body(self, ds, bp, nx, nt):
        spot,rate=self.spot+ds,self.rate+bp/10000
        if spot<=0 or abs(rate*self.expiry)>100:
            raise ValueError('candidate spot or financing out of range')
        # The same carry convention as the supplied anchor. Holding any
        # anchor spread fixed allows user-supplied reference forwards.
        def cash_forward(s,r):
            b=r-self.yield_
            return (s-sum(d*math.exp(-b*when) for when,d in self.cash))*math.exp(b*self.expiry)
        f=self.forward+(cash_forward(spot,rate)-cash_forward(self.spot,self.rate))
        if not math.isfinite(f) or f<=0:
            raise ValueError('candidate forward must be positive')
        # Re-send the *original* American B/A at the new spot/rate.
        rows=[(spot,self.expiry,rate,self.yield_,f,nx,nt,len(self.cash),len(self.quotes)),*self.cash,*self.quotes]
        return spot,rate,f,''.join(' '.join(map(str,row))+'\n' for row in rows)


def best_coverage(intervals,forward):
    """Most intervals with a common point; touching closed ends count."""
    if not intervals:
        return 0,'',''
    events=defaultdict(lambda:[0,0])
    for lo,hi in intervals:
        events[lo][0]+=1
        events[hi][1]+=1
    points=sorted(events)
    counts=[]
    active=0
    for i,x in enumerate(points):
        starts,ends=events[x]
        at=active+starts
        counts.append((at,x,x))
        active=at-ends
        if i+1<len(points):
            counts.append((active,x,points[i+1]))
    maximum=max(c for c,_,_ in counts)
    # Merge connected pieces of maximal coverage, then select the closest
    # to the tested forward with a deterministic lower-end tie break.
    segments=[]
    for lo,hi in sorted((l,h) for c,l,h in counts if c==maximum):
        if segments and segments[-1][1]>=lo:
            segments[-1]=(segments[-1][0],max(hi,segments[-1][1]))
        else:
            segments.append((lo,hi))
    lo,hi=min(segments,key=lambda z:(max(z[0]-forward,forward-z[1],0.),z[0]))
    return maximum,lo,hi


def paired(rows):
    return {float(r['strike']):(float(r['parity_forward_low']),float(r['parity_forward_high']))
            for r in rows if r['parity_forward_low'] and r['parity_forward_high']}


def measure(model, basis, rows, ds, bp, s, r, f, t, both):
    p=paired(rows)
    discount=math.exp(-r*t)
    residual={k:max(l-f,f-h,0.)*discount for k,(l,h) in p.items()}
    # Compare against exactly the baseline-reliable strikes even if a
    # candidate loses them. Also expose gained and lost overall coverage.
    fixed=[residual[k] for k in basis if k in residual]
    score=list(residual.values())
    best,lo,hi=best_coverage(list(p.values()),f)
    status=[z['pair_status'] for z in rows]
    return (model,ds,bp,s,r,f,both,len(score),len(basis),len(fixed),sum(v==0 for v in fixed),
            sum(v==0 for v in score),len(basis)-len(fixed),max(fixed,default=''),
            statistics.median(fixed) if fixed else '',max(score,default=''),lo,hi,best,
            *(status.count(x) for x in ('overlap','disjoint','one_side','no_band')))


def replay(exe, chain, cases, nx, nt, jobs):
    both=sum(0<=cb<=ca and 0<=pb<=pa for _,cb,ca,pb,pa in chain.quotes)

    def native(stress):
        ds,bp=stress
        s,r,f,body=chain.body(ds,bp,nx,nt)
        proc=subprocess.run([str(exe.resolve())],input=body,text=True,capture_output=True,check=True,timeout=600,
                            env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'})
        records=list(csv.DictReader(StringIO(proc.stdout)))
        if len(records)!=2*len(chain.quotes) or 'parity_forward_low' not in records[0]:
            raise ValueError('expected parity-enabled american_european_smile output')
        return s,r,f,{m:[x for x in records if x['model']==m] for m in MODELS}

    s,r,f,base=native((0.,0.))
    basis={m:set(paired(rows)) for m,rows in base.items()}
    yield from (measure(m,basis[m],base[m],0.,0.,s,r,f,chain.expiry,both) for m in MODELS)
    cases=list(dict.fromkeys(c for c in cases if c!=(0.,0.)))
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for (ds,bp),(s,r,f,values) in zip(cases,pool.map(native,cases),strict=True):
            for m in MODELS:
                yield measure(m,basis[m],values[m],ds,bp,s,r,f,chain.expiry,both)


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('exe',type=Path)
    args.add_argument('chain',type=Path)
    args.add_argument('--spot-shifts',type=float,nargs='+',default=[0.,.5,.75,.85,1.,1.2])
    args.add_argument('--rate-shifts-bp',type=float,nargs='+',default=[-100.,0.,100.])
    args.add_argument('--case',type=float,nargs=2,action='append',metavar=('SPOT_SHIFT','RATE_BP'),
                      help='explicit scenario, repeatable; replaces the Cartesian grid other than baseline')
    args.add_argument('--space',type=int)
    args.add_argument('--time',type=int)
    args.add_argument('--jobs',type=int,default=2)
    args.add_argument('output',type=Path)
    a=args.parse_args()
    q=Chain.read(a.chain)
    cases=list(map(tuple,a.case)) if a.case else list(product(a.spot_shifts,a.rate_shifts_bp))
    if not all(math.isfinite(x) for zz in cases for x in zz) or not 1<=a.jobs<=16:
        args.error('inputs must be finite and jobs must be in 1..16')
    with a.output.open('w',encoding='utf-8',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(FIELDS)
        for row in replay(a.exe,q,cases,a.space or q.nx,a.time or q.nt,a.jobs):
            out.writerow(row)
            f.flush()


if __name__=='__main__':
    main()
