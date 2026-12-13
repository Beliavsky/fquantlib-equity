"""Independent exact/pre-drop and conditional Gaussian quadrature quotes."""
import argparse
from math import erfc, exp, fsum, log, pi, sqrt

SPOT, R, Q, CHANGE, EX_DATE, CASH = 100.0, .08, .01, .125, .375, 10.0
CORE, WING, POST, MASS = .19, .54, .27, .14

# (right, strike, expiry, is expiry before the drop?)
TRAIN = [
    (-1, 95, .08, False), (1, 105, .08, False), (1, 97, .125, False), (-1, 112, .125, False),
    (-1, 91, .25, False), (1, 110, .25, False), (-1, 92, .375, True), (1, 108, .375, True),
    (-1, 83, .375, False), (1, 98, .375, False), (1, 108, .375, False), (-1, 92, .375, False),
    (-1, 85, .55, False), (1, 106, .55, False), (-1, 99, .75, False), (1, 116, .75, False),
]
HELD = [
    (-1, 98, .08, False), (1, 103, .125, False), (-1, 100, .25, False), (1, 115, .25, False),
    (1, 100, .375, True), (-1, 100, .375, True), (1, 100, .375, False), (-1, 100, .375, False),
    (1, 94, .55, False), (-1, 103, .65, False), (1, 100, .75, False), (-1, 112, .75, False),
]


def black(side, f, k, d, w):
    if f == 0 or w == 0:
        return d*max(0, side*(f-k))
    s = sqrt(w)
    d1 = log(f/k)/s+s/2
    return side*d*(f*erfc(-side*d1/sqrt(2))-k*erfc(-side*(d1-s)/sqrt(2)))/2


def components(t):
    return ((1-MASS, CORE**2*t),
            (MASS, CORE**2*min(t, CHANGE)+WING**2*max(0.0, t-CHANGE)))


def price(side, k, t, before, n=64000):
    if t < EX_DATE or (t == EX_DATE and before):
        f, d = SPOT*exp((R-Q)*t), exp(-R*t)
        return fsum(mass*black(side,f,k,d,w) for mass,w in components(t))
    # This integral also handles payoff at expiry on the event, using
    # the actual floored spot instead of the analytical shifted strike.
    h = t-EX_DATE
    carry, df, w_post = exp((R-Q)*h), exp(-R*h), POST**2*h
    step = 20/n
    integrals = []
    for mass,w in components(EX_DATE):
        def integrand(j):
            z = -10+(j+.5)*step
            x = SPOT*exp((R-Q)*EX_DATE-w/2+sqrt(w)*z)
            return exp(-z*z/2)*black(side,max(0,x-CASH)*carry,k,df,w_post)
        integrals.append(mass*fsum(map(integrand,range(n))))
    return fsum(integrals)*step*exp(-R*EX_DATE)/sqrt(2*pi)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fortran",action="store_true")
    args=parser.parse_args()
    assert not {(k,t) for _,k,t,_ in TRAIN} & {(k,t) for _,k,t,_ in HELD}
    for label, rows in (("train", TRAIN), ("held", HELD)):
        if args.fortran:
            print(f"    type(cash_calibration_quote), parameter :: {label}(*)=[ &")
        else:
            print(f"{label}: side,strike,expiry,before_drop,price")
        for i,(side,k,t,before) in enumerate(rows):
            a,b=(price(side,k,t,before,n) for n in (64000,128000))
            if abs(a-b)>2e-7:
                raise ValueError("independent quadrature did not stabilize")
            if args.fortran:
                print(f"        cash_calibration_quote({side},{float(k)}_dp,{t}_dp,{b:.12f}_dp,.{str(before).lower()}.)"
                      + ("]" if i==len(rows)-1 else ", &"))
            else:
                print(f"{side},{k},{t},{before},{b:.12f}")
