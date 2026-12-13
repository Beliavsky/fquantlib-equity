"""Regenerate piecewise Heston European fixtures with QuantLib 1.41."""
import csv
import itertools
from pathlib import Path
import QuantLib as ql

assert ql.__version__ == '1.41'
A=(1.6,.035,.44,-.72)
B=(3.1,.075,.72,-.35)
C=(.6,.095,.61,-.1)
case_specs=[([.5,1.],(A,B)),([.5,1.],(B,A)),([.5,1.],(A,A)),
            ([.25,.5,1.],(C,B,A))]
today=ql.Date(1,1,2025)
ql.Settings.instance().evaluationDate=today
r=ql.YieldTermStructureHandle(ql.FlatForward(today,.037,ql.Actual360()))
q=ql.YieldTermStructureHandle(ql.FlatForward(today,.012,ql.Actual360()))
s=ql.QuoteHandle(ql.SimpleQuote(100.))
path=Path(__file__).resolve().parents[1]/'fixtures'/'heston_ptd_quantlib.csv'
with path.open('w',newline='') as f:
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow('case side t strike price'.split())
    for case,(ends,buckets) in enumerate(case_specs,1):
        params=[]
        for col in (1,0,2,3):
            p=ql.PiecewiseConstantParameter(ends[:-1],ql.NoConstraint())
            for j,b in enumerate(buckets):
                p.setParam(j,b[col])
            params.append(p)
        model=ql.PiecewiseTimeDependentHestonModel(r,q,s,.041,*params,ql.TimeGrid(ends))
        engine=ql.AnalyticPTDHestonEngine(model,192)
        for days,k,side in itertools.product((45,90,179,180,181,270,360),(70.,85.,100.,120.,150.),(-1,1)):
            op=ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.EuropeanExercise(today+days))
            op.setPricingEngine(engine)
            writer.writerow([case,side,format(days/360,'.17g'),format(k,'.17g'),format(op.NPV(),'.17g')])
