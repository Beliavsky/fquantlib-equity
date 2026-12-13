"""Independent QuantLib 1.41 Spot-model prices for mixed cash-dividend strips."""
import argparse
import csv
from pathlib import Path

import QuantLib as ql

MARKETS = [
    (110., 28, .05, 0., .25, (1,), (3.,)),
    (100., 180, .03, .01, .22, (15, 130), (3.5, 2.)),
    (85., 220, -.01, .02, .30, (50, 51), (2., 4.)),
]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    if ql.__version__!="1.41":
        p.error("use QuantLib Python 1.41")
    today=ql.Date(4,1,2024)
    ql.Settings.instance().evaluationDate=today
    dc=ql.Actual365Fixed()
    with args.output.open("w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(["market","side","spot","strike","t","r","q","vol","n","time1","cash1","time2","cash2","price"])
        for m,(s,days,r,q,vol,exdays,cash) in enumerate(MARKETS,1):
            rate=ql.YieldTermStructureHandle(ql.FlatForward(today,r,dc))
            div=ql.YieldTermStructureHandle(ql.FlatForward(today,q,dc))
            sig=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today,ql.NullCalendar(),vol,dc))
            process=ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(s)),div,rate,sig)
            exercise=ql.AmericanExercise(today,today+days)
            payments=[ql.FixedDividend(x,today+d) for d,x in zip(exdays,cash)]
            engine=ql.FdBlackScholesVanillaEngine(process,payments,1800,2000,2)
            pairs=[v for d,x in zip(exdays,cash) for v in (d/365,x)]+[0.,0.]*(2-len(cash))
            for multiplier in (.84,.90,.96,1.02,1.08,1.14):
                for side in (1,-1):
                    k=s*multiplier
                    payoff=ql.PlainVanillaPayoff(ql.Option.Call if side==1 else ql.Option.Put,k)
                    option=ql.VanillaOption(payoff,exercise)
                    option.setPricingEngine(engine)
                    w.writerow([m,side,s,k,days/365,r,q,vol,len(cash),*pairs,option.NPV()])


if __name__=="__main__":
    main()
