"""Evaluate QuantLib 1.41's published BSMHullWhite step equations.

The Python wheel does not bind HybridHestonHullWhiteProcess itself. Use the
source equations for stock and variance, and call QuantLib's bound rate
process, HullWhite bond model and discount curve for their substeps.
"""
import csv
from itertools import product
from math import exp, log, sqrt
from pathlib import Path

import QuantLib as ql


def main():
    if ql.__version__ != "1.41":
        raise RuntimeError("Use QuantLib 1.41 to generate the fixture")
    day = ql.Date(2, 1, 2025)
    dc = ql.Actual365Fixed()
    fname = Path(__file__).resolve().parents[1] / "fixtures" / "hybrid_hw_step.csv"
    with fname.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("horizon,s,h,S,V,r,r0,q,a,eta,kappa,theta,sigma,xi,rho,z0,z1,z2,S1,V1,r1,weight".split(","))
        for (T, s, h), (a, eta), (r0, q), rho, (S, v, r, z0, z1, z2) in product(
            ((2.0, 0.0, 0.25), (4.0, 2.0, 0.125), (2.0, 1.75, 0.25)),
            ((0.18, 0.013), (0.65, 0.057)), ((0.03, 0.01), (-0.015, 0.025)), (-0.65, 0.55),
            ((100.0, 0.049, 0.036, 0.4, -0.9, 0.2), (83.0, -0.008, -0.045, -0.5, 0.2, 0.7),
             (118.0, 0.008, 0.055, -1.3, 1.2, -0.4)),
        ):
            t = s + h
            kappa, theta, sigma, xi = 0.45, 0.035, 0.55, -0.49
            curve = ql.YieldTermStructureHandle(ql.FlatForward(day, r0, dc))
            process = ql.HullWhiteForwardProcess(curve, a, eta)
            process.setForwardMeasureTime(T)
            model = ql.HullWhite(curve, a, eta)
            eaT, eat, eas = exp(-a*T), exp(-a*t), exp(-a*s)
            iat, ias = 1/eat, 1/eas
            vol = sqrt(max(0, v))
            df = log(curve.discount(t)/curve.discount(s))
            mu = (-(q+0.5*vol**2)*h - df
                  - rho*eta*vol/a*(h-(eaT/a)*(iat-ias))
                  + (r-process.alpha(s))*process.B(s,t)
                  + eta**2/(2*a*a)*(h+2/a*(eat-eas)-(eat*eat-eas*eas)/(2*a))
                  - eta**2/(a*a)*(h-(1-eat*ias)/a-eaT*(iat-2*ias+eat*ias*ias)/(2*a)))
            v1 = vol**2*h + eta**2/(a*a)*(h-2/a*(1-eat*ias)+(1-(eat*ias)**2)/(2*a))
            v1 += 2*eta*vol*rho/a*(h-(1-eat*ias)/a)
            v2 = process.variance(s,r,h)
            v12 = (1-eat*ias)*(eta*vol/a*rho+eta**2/(a*a))-eta**2/(2*a*a)*(1-(eat*ias)**2)
            bound = sqrt(1-xi*xi)-sqrt(2.220446049250313e-16)
            Rt = min(bound,max(-bound,v12/sqrt(v1*v2)))
            z_rate = Rt*z0 - Rt*xi/sqrt(1-xi*xi)*z1 + sqrt(1-Rt*Rt/(1-xi*xi))*z2
            rn = process.evolve(s,r,h,z_rate)
            vn = v+kappa*(theta-vol*vol)*h + sigma*vol*sqrt(h)*(xi*z0+sqrt(1-xi*xi)*z1)
            sn = S*exp(mu+sqrt(v1)*z0)
            weight = curve.discount(T)/model.discountBond(t,T,rn)
            w.writerow((T,s,h,S,v,r,r0,q,a,eta,kappa,theta,sigma,xi,rho,z0,z1,z2,sn,vn,rn,weight))


if __name__ == "__main__":
    main()
