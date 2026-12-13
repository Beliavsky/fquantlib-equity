"""Synthetic SVI calibration panels with independent Black quotes."""
import csv
from math import exp
from generate_svi_fixture import variance,black
from test_european_parity_chain import FIX,HEAD

DATES = ("2024-06-01","2024-12-01","2025-06-01")
DF = (.985,.967,.944)
FWD = (102.,107.,109.)
RATE_NODES = [("2024-06-01",.985),("2024-09-01",.975),("2024-12-01",.967),
              ("2025-02-01",.958),("2025-06-01",.944)]
WING_KNOTS = (-.50,-.48,-.44,-.4,-.375,-.35,.35,.375,.4,.44,.48,.50)
ORDERED = ((.035,.05,0.,0.,.20),(.050,.10,0.,0.,.10),(.17,0.,0.,0.,1.))
CROSSED = ((.050,.05,0.,0.,.20),(.035,.10,0.,0.,.10))
ORDERED_KNOTS = (WING_KNOTS,tuple(k+.04 for k in WING_KNOTS),tuple(k-.04 for k in WING_KNOTS))


def write_quotes(path,params,knots):
    with path.open("w",newline="") as f:
        f.write(HEAD)
        writer = csv.writer(f,lineterminator="\n")
        for e,d,forward,p,ks in zip(DATES,DF,FWD,params,knots):
            for k in ks:
                call,put = black(k,variance(k,*p))
                h = min(.0002,.1*call,.1*put)*d*forward
                call,put = call*d*forward,put*d*forward
                writer.writerow([e,"E",forward*exp(k),call-h,call+h,put-h,put+h])


def main():
    with (FIX/"example_svi_calendar_rates.csv").open("w",newline="") as f:
        f.write("date,discount\n")
        csv.writer(f,lineterminator="\n").writerows(RATE_NODES)
    write_quotes(FIX/"example_svi_calendar_ordered.csv",ORDERED,ORDERED_KNOTS)
    write_quotes(FIX/"example_svi_calendar_crossed.csv",CROSSED,(WING_KNOTS,WING_KNOTS))


if __name__ == "__main__":
    main()
