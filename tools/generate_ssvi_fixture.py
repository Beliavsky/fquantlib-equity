"""Generate a synthetic SSVI panel using independent Black pricing."""
import csv
from math import exp,sqrt
from generate_svi_fixture import black
from test_european_parity_chain import FIX,HEAD

PARAMS = (-.62,.65,.28)
MARKETS = (("2024-06-01",.985,102.,.05),("2024-12-01",.967,107.,.10),("2025-06-01",.944,109.,.18))
KNOTS = (-.42,-.32,-.23,-.15,-.08,0.,.075,.149,.237,.326,.415)


def variance(k,theta,params):
    rho,eta,gamma = params
    z = k*eta/(theta**gamma*(1+theta)**(1-gamma))
    return theta*(1+rho*z+sqrt(1+2*rho*z+z*z))/2


def write_quotes(path,params=PARAMS,markets=MARKETS):
    with path.open("w",newline="") as q:
        q.write(HEAD)
        writer = csv.writer(q,lineterminator="\n")
        for j,(expiry,d,f,theta) in enumerate(markets):
            p = params if len(params)==3 and isinstance(params[0],float) else params[j]
            for k in KNOTS:
                c,u = black(k,variance(k,theta,p))
                h = min(.00005,.1*c,.1*u)*d*f
                c,u = c*d*f,u*d*f
                writer.writerow([expiry,"E",f*exp(k),c-h,c+h,u-h,u+h])


if __name__ == "__main__":
    write_quotes(FIX/"example_ssvi_quotes.csv")
