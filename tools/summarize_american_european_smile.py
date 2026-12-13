"""Print aggregate coverage, parity and model shifts; do not copy raw quotes."""
import argparse
import collections
import csv
import math
from pathlib import Path
import statistics


def read(path):
    with path.open(newline='') as stream:
        data=list(csv.DictReader(stream))
    rows={(r['model'],r['strike']):r for r in data}
    if len(rows)!=len(data):
        raise ValueError('duplicate model and strike')
    return rows


def center(row,side):
    return (float(row[side+'_black_bid_iv'])+float(row[side+'_black_ask_iv']))/2


def summary(rows,df,forward):
    out={}
    for model in ('spot_jump','escrowed'):
        data=[r for (m,_),r in rows.items() if m==model]
        c=collections.Counter(r['pair_status'] for r in data)
        parity=[]
        for r in data:
            if 'parity_forward_low' in r:
                if r['parity_forward_low']:
                    parity.append(tuple(float(r[k]) for k in ('parity_forward_low','parity_forward_high')))
            elif all(r[side+'_book']=='0' and all(r[side+'_eur_'+e+'_status']=='0' for e in ('bid','ask'))
                     for side in ('call','put')):
                k=float(r['strike'])
                parity.append((k+(float(r['call_eur_bid'])-float(r['put_eur_ask']))/df,
                               k+(float(r['call_eur_ask'])-float(r['put_eur_bid']))/df))
        out[model]=(c,parity)
        print(model,dict(c), 'paired_price_bands',len(parity))
        if parity:
            lows,highs=zip(*parity)
            print('  forward intersection bounds',max(lows),min(highs),
                  'median implied forward',statistics.median((a+b)/2 for a,b in parity),
                  'containing supplied forward',sum(a<=forward<=b for a,b in parity))
            endpoints=sorted(set(lows+highs))
            trials=endpoints+[(a+b)/2 for a,b in zip(endpoints,endpoints[1:])]
            count,f=max((sum(a<=x<=b for a,b in parity),x) for x in trials)
            print('  best ex-post coverage holding converted prices fixed',count,'at',f)
        gaps=[float(r['gap'])*100 for r in data if r['pair_status']=='disjoint']
        if gaps:
            print('  gap in volatility points: min, median, max',min(gaps),statistics.median(gaps),max(gaps))
    strikes=[k for m,k in rows if m=='spot_jump']
    for side in ('call','put'):
        both=[(rows['spot_jump',k],rows['escrowed',k]) for k in strikes
              if rows['spot_jump',k][side+'_status']==rows['escrowed',k][side+'_status']=='0']
        shifts=[100*(center(a,side)-center(b,side)) for a,b in both]
        if shifts:
            print(side,'comparable bands',len(shifts),'max absolute model shift',max(map(abs,shifts)))
    return out


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('results',type=Path)
    cli.add_argument('inputs',type=Path)
    cli.add_argument('--coarse',type=Path)
    a=cli.parse_args()
    with a.inputs.open() as stream:
        _,t,r,_,forward,*_=map(float,stream.readline().split())
    fine=read(a.results)
    summary(fine,math.exp(-r*t),forward)
    if a.coarse:
        coarse=read(a.coarse)
        if fine.keys()!=coarse.keys():
            raise ValueError('grid runs selected different rows')
        print('grid pair status changes',sum(f['pair_status']!=coarse[k]['pair_status'] for k,f in fine.items()))
        changes=[]
        for key,f in fine.items():
            c=coarse[key]
            for side in ('call','put'):
                if f[side+'_status']==c[side+'_status']=='0':
                    changes.append(100*abs(center(f,side)-center(c,side)))
        if changes:
            print('max grid change in center (volatility points)',max(changes))


if __name__=='__main__':
    main()
