"""Independent one-exercise-date benchmark by Gaussian quadrature."""
import argparse
import csv
from math import exp, log, pi, sqrt

from scipy.integrate import quad
from scipy.special import ndtr


def european(side, s, k, t, r, q, v):
    if s <= 0:
        return k * exp(-r*t) if side == -1 else 0.
    sd = v*sqrt(t)
    d1 = (log(s/k)+(r-q)*t)/sd + .5*sd
    d2 = d1-sd
    return side*(s*exp(-q*t)*ndtr(side*d1)-k*exp(-r*t)*ndtr(side*d2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    with open(args.output, "w", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(["side", "s", "k", "t", "r", "q", "vol", "exercise_time", "cash_at_exercise", "price"])
        for side in (1,-1):
            for s,t,r,q,v,h in [
                (95., .25, .06, .01, .25, .10),
                (109., .17, .03, .08, .20, .15),
                (87., .40, .09, .04, .35, .20),
                (115., .07, .05, .12, .28, .03),
            ]:
                for cash in (0., 3.5):
                    def integrand(z):
                        spot = max(0.,s*exp((r-q-.5*v*v)*h+v*sqrt(h)*z)-cash)
                        value = max(0., side*(spot-100.), european(side,spot,100.,t-h,r,q,v))
                        return value*exp(-.5*z*z)/sqrt(2*pi)
                    price,err = quad(integrand,-12,12,epsabs=2e-10,epsrel=2e-12,limit=400)
                    if err > 2e-8:
                        raise RuntimeError(f"quadrature error estimate {err}")
                    w.writerow((side,s,100.,t,r,q,v,h,cash,exp(-r*h)*price))


if __name__ == '__main__':
    main()
