"""Synthetic eSSVI panel: changing skew under explicit calendar constraints."""
import csv
from math import exp
from generate_svi_fixture import black
from generate_ssvi_fixture import variance
from test_european_parity_chain import FIX,HEAD

MARKETS = (("2024-06-01",.985,102.,.035),("2024-12-01",.967,107.,.095),
           ("2025-06-01",.944,109.,.215),("2025-12-01",.912,115.,.38))
KNOTS = (-.48,-.39,-.31,-.24,-.17,-.10,-.034,.032,.10,.176,.246,.326,.43)
ETA,GAMMA = .68,.28
SLOPE = (-.75,.72,-.22,.80)


def rhos():
    s = previous = 0.
    for (_,_,_,t),u in zip(MARKETS,SLOPE):
        g = (t/(1+t))**(1-GAMMA)
        s += u*(g-previous)
        yield s/g
        previous = g


def main():
    with (FIX/"example_essvi_rates.csv").open("w",newline="") as f:
        f.write("date,discount\n")
        csv.writer(f,lineterminator="\n").writerows((e,d) for e,d,_,_ in MARKETS)
    with (FIX/"example_essvi_quotes.csv").open("w",newline="") as f:
        f.write(HEAD)
        writer = csv.writer(f,lineterminator="\n")
        for (day,d,forward,t),rho in zip(MARKETS,rhos()):
            for k in KNOTS:
                c,p = black(k,variance(k,t,(rho,ETA,GAMMA)))
                c,p = c*d*forward,p*d*forward
                width = min(.005,.1*c,.1*p)
                writer.writerow([day,"E",forward*exp(k),c-width,c+width,p-width,p+width])


if __name__ == "__main__":
    main()
