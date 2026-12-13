"""Generate synthetic raw-SVI bid/ask pairs with independent Black prices."""
import csv
from math import erfc,exp,hypot,sqrt
from test_european_parity_chain import FIX, HEAD

# Expiry, discount, forward, minimum variance, b, rho, m, sigma.
SLICES = (("2024-08-28",.982,102.,.032,.13,-.43,.02,.15),
          ("2025-02-28",.951,107.,.061,.19,.37,-.014,.18),
          ("2025-08-28",.929,105.,.085,0.,0.,0.,1.))
KNOTS = (-.32,-.23,-.16,-.10,-.06,-.015,.031,.073,.121,.181,.24,.31)


def variance(k,theta,b,rho,m,sigma):
    return theta+b*(hypot(k-m,sigma)+rho*(k-m)-sigma*sqrt(1-rho*rho))


def black(k,w):
    v = sqrt(w)
    d1 = -k/v+v/2
    d2 = d1-v
    if k >= 0:
        c = .5*(erfc(-d1/sqrt(2))-exp(k)*erfc(-d2/sqrt(2)))
        p = c+exp(k)-1
    else:
        p = .5*(exp(k)*erfc(d2/sqrt(2))-erfc(d1/sqrt(2)))
        c = p+1-exp(k)
    return c,p


def main():
    with (FIX/"example_svi_quotes.csv").open("w",newline="") as q,\
         (FIX/"example_svi_rates.csv").open("w",newline="") as r:
        q.write(HEAD)
        r.write("date,discount\n")
        writer = csv.writer(q)
        for expiry,d,f,*params in SLICES:
            csv.writer(r).writerow([expiry,d])
            for k in KNOTS:
                c,p = black(k,variance(k,*params))
                h = min(.0002,.1*c,.1*p)*d*f
                c,p = c*d*f,p*d*f
                writer.writerow([expiry,"E",f*exp(k),c-h,c+h,p-h,p+h])


if __name__ == "__main__":
    main()
