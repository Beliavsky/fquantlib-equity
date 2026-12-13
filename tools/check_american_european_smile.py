"""Validate both American-to-European paths against QuantLib 1.41."""
import argparse
import csv
from io import StringIO
import math
from pathlib import Path
import subprocess

import QuantLib as ql
from scipy.optimize import brentq
from scipy.special import ndtr


def setup(s,r):
    today=ql.Date(3,3,2025)
    ql.Settings.instance().evaluationDate=today
    dc=ql.Actual365Fixed()
    quote=ql.SimpleQuote(.25)
    spot=ql.QuoteHandle(ql.SimpleQuote(s))
    rate=ql.YieldTermStructureHandle(ql.FlatForward(today,r,dc))
    yield_=ql.YieldTermStructureHandle(ql.FlatForward(today,0.,dc))
    vols=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today,ql.NullCalendar(),ql.QuoteHandle(quote),dc))
    return today,quote,ql.BlackScholesMertonProcess(spot,yield_,rate,vols)


def case(today,quote,proc,k,sid,days,cd,cash,american,escrowed):
    payoff=ql.PlainVanillaPayoff(ql.Option.Call if sid==1 else ql.Option.Put,k)
    ex=ql.AmericanExercise(today,today+days) if american else ql.EuropeanExercise(today+days)
    opt=ql.VanillaOption(payoff,ex)
    eng=ql.FdBlackScholesVanillaEngine
    opt.setPricingEngine(eng(proc,[ql.FixedDividend(cash,today+cd)],1200,650,2,
                             ql.FdmSchemeDesc.CrankNicolson(),False,0.,
                             eng.Escrowed if escrowed else eng.Spot))
    def priced(v):
        quote.setValue(v)
        return opt.NPV()
    return priced


def black(side,f,k,df,sd):
    if sd==0:
        return df*max(0.,side*(f-k))
    d=math.log(f/k)/sd+sd/2
    return df*side*(f*ndtr(side*d)-k*ndtr(side*(d-sd)))


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('exe',type=Path)
    cli.add_argument('--write-fixture',type=Path)
    args=cli.parse_args()
    assert ql.__version__=='1.41',ql.__version__
    s,r,days,cd,cash=100.,.045,365,110,8.
    t=days/365.
    f=(s-cash*math.exp(-r*cd/365))*math.exp(r*t)
    today,quote,proc=setup(s,r)
    strikes=(90.,100.,110.,120.)
    vols=[(.23,.25,.24,.26),(.235,.255,.248,.266),(.24,.25,.275,.29),(.25,.26,.255,.27)]
    source=[]
    for k,(cb,ca,pb,pa) in zip(strikes,vols,strict=True):
        price_c=case(today,quote,proc,k,1,days,cd,cash,True,False)
        price_p=case(today,quote,proc,k,-1,days,cd,cash,True,False)
        source.append((k,price_c(cb),price_c(ca),price_p(pb),price_p(pa)))
    body=[(s,t,r,0.,f,480,680,1,len(strikes)),(cd/365,cash),*source]
    text=''.join(' '.join(map(str,row))+'\n' for row in body)
    if args.write_fixture is not None:
        args.write_fixture.write_text(text,encoding='ascii')
    p=subprocess.run([str(args.exe.resolve())],input=text,text=True,capture_output=True,check=True,timeout=300)
    rows=list(csv.DictReader(StringIO(p.stdout)))
    assert len(rows)==2*len(strikes)
    err_iv,err_eur,err_black=[],[],[]
    for j,data in enumerate(source):
        k,*endpoints=data
        for row in rows[2*j:2*j+2]:
            esc=row['model']=='escrowed'
            for tag,side,qs in [('call',1,endpoints[:2]),('put',-1,endpoints[2:])]:
                assert row[tag+'_status']=='0',row
                am=case(today,quote,proc,k,side,days,cd,cash,True,esc)
                eu=case(today,quote,proc,k,side,days,cd,cash,False,esc)
                for name,mark in zip(('bid','ask'),qs,strict=True):
                    iv=brentq(lambda v:am(v)-mark,.06,.8,xtol=2e-9)
                    target=eu(iv)
                    equiv=brentq(lambda v:black(side,f,k,math.exp(-r*t),v*math.sqrt(t))-target,0,1.)
                    err_iv.append(abs(iv-float(row[tag+'_model_'+name+'_iv'])))
                    err_eur.append(abs(target-float(row[tag+'_eur_'+name])))
                    err_black.append(abs(equiv-float(row[tag+'_black_'+name+'_iv'])))
    print(f'{len(err_iv)} independent endpoints: max model IV {max(err_iv):.8g}; '
          f'European price {max(err_eur):.8g}; Black IV {max(err_black):.8g}')
    assert max(err_iv)<.0005 and max(err_eur)<.01 and max(err_black)<.0005
    assert [r['pair_status'] for r in rows if r['model']=='spot_jump']==['overlap','overlap','disjoint','overlap']


if __name__=='__main__':
    main()
