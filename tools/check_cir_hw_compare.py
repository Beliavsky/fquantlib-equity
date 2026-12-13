"""Independent matched-curve prices: CIR complex transform + Gaussian convolution at rho=0."""
import cmath
import csv
from io import StringIO
import math
from pathlib import Path
import subprocess
import sys

import mpmath as mp
from scipy.integrate import quad
from scipy.special import ndtr


def transform(t, p, lam):
    r0, k, theta, eta, _ = p
    if eta == 0.0:
        b = -math.expm1(-k*t)/k if k else t
        return cmath.exp(-lam*(r0*b+theta*(t-b)))
    g = cmath.sqrt(k*k+2*eta*eta*lam)
    e = cmath.exp(-g*t)
    h = (g+k)+(g-k)*e
    return cmath.exp(2*k*theta/eta**2*(cmath.log(2*g/h)+(k-g)*t/2)-2*lam*(1-e)*r0/h)


def reference_match(t, p):
    with mp.workdps(55):
        r0, k, theta, eta, _ = map(mp.mpf, p)
        T = mp.mpf(t)
        if eta == 0:
            return (transform(t,p,1).real, 0.)
        def log_l(lam):
            g = mp.sqrt(k*k+2*eta**2*lam)
            u = -mp.expm1(-g*T)
            h = 2*g+(k-g)*u
            return 2*k*theta/eta**2*(mp.log(2*g/h)+(k-g)*T/2)-2*lam*u*r0/h
        return float(mp.exp(log_l(1))), float(mp.diff(log_l,mp.mpf(1),2))


def cir_price(s, t, q, sigma, p, forward, disc, ratio, side, alpha=.9):
    assert p[-1] == 0.
    logk = math.log(ratio)
    def integrand(u):
        z = 1+alpha+1j*u
        m = transform(t,p,1-z)/disc * cmath.exp(z*math.log(disc)+(z*z-z)*sigma**2*t/2)
        return (cmath.exp(-1j*u*logk)*m/((z-1)*z)).real
    integral = quad(integrand,0,18/(sigma*math.sqrt(t)),epsabs=2e-12,limit=350)[0]
    call = s*math.exp(-q*t-alpha*logk)*integral/math.pi
    return call if side==1 else call+disc*forward*(ratio-1)


def black(f,k,d,var,side):
    if var==0:
        return d*max(side*(f-k),0.)
    w=math.sqrt(var)
    d1=math.log(f/k)/w+w/2
    return d*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-w)))


def native(exe, t, q, vol, p, opts, grid):
    spec = [[100,t,q,vol,*p,*grid,len(opts)],*opts]
    body = "".join(" ".join(map(str,line))+"\n" for line in spec)
    run = subprocess.run([exe],input=body,text=True,check=True,capture_output=True,timeout=720)
    lines=run.stdout.splitlines()
    header = {key[2:]:float(value) for key,value in (line.split("=") for line in lines[:5])}
    rows = list(csv.DictReader(StringIO("\n".join(lines[5:]))))
    assert len(rows)==len(opts)
    return header,rows


def main():
    exe = str(Path(sys.argv[1]).resolve())
    curves=[("seven_year",7.,.22,(.025,.25,.04,.20,0.),(864,228,840,1),.007),
            ("two_year",2.,.20,(.025,.35,.035,.18,0.),(512,128,500,1),.003),
            ("feller",2.,.24,(.035,.7,.045,.14,0.),(512,128,500,1),.003),
            ("deterministic",2.,.20,(.025,.35,.035,0.,0.),(128,32,120,1),1e-10)]
    opts=[(-1,.7),(-1,.85),(1,1.),(1,1.15),(1,1.3),(1,1.6)]
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["case","rho","side","strike_ratio","cir","cir_reference","hw_variance","hw_diffusion",
                     "cir_minus_hw_variance","cir_grid_error","cir_refinement"])
    for name,t,sigma,pars,grid,tol in curves:
        q=.015
        disc,var=reference_match(t,pars)
        r0,k,_,eta,rho=pars
        f=100*math.exp(-q*t)/disc
        kernel=lambda u: -math.expm1(-k*u)/k if k else u
        j1=quad(kernel,0,t,epsabs=1e-12)[0]
        j2=quad(lambda u:kernel(u)**2,0,t,epsabs=1e-12)[0]
        vm=math.sqrt(var/j2)
        inst=eta*math.sqrt(r0)
        compare=[(-1,.85),(1,1.),(1,1.3)] if name=="feller" else opts
        h,a=native(exe,t,q,sigma,pars,compare,grid)
        _,coarse=native(exe,t,q,sigma,pars,compare,(*(max(16,x//2) for x in grid[:3]),grid[3]))
        assert abs(h["discount"]-disc)<3e-14
        assert abs(h["forward"]-f)<1e-11
        assert abs(h["rate_variance"]-var)<3e-9
        assert abs(h["hw_variance_match_vol"]-vm)<3e-8
        for (side,ratio),row,prev in zip(compare,a,coarse,strict=True):
            assert all(int(row[col])==0 for col in ("cir_status","hw_variance_status","hw_diffusion_status")),row
            ref=cir_price(100,t,q,sigma,pars,f,disc,ratio,side)
            alt=cir_price(100,t,q,sigma,pars,f,disc,ratio,side,alpha=.45)
            assert abs(ref-alt)<1e-10
            circ,hwv,hwi=(float(row[col]) for col in ("cir","hw_variance","hw_diffusion"))
            ce=circ-ref
            dv=hwv-black(f,f*ratio,disc,sigma**2*t+var,side)
            di=hwi-black(f,f*ratio,disc,sigma**2*t+inst**2*j2,side)
            writer.writerow([name,rho,side,ratio,circ,ref,hwv,hwi,circ-hwv,ce,circ-float(prev["cir"])])
            sys.stdout.flush()
            assert abs(ce)<tol,(name,ratio,ce,tol)
            assert max(abs(dv),abs(di))<3e-7,(dv,di)
        if name=="seven_year":
            # Verify signed-correlation HW independently without treating a
            # rho=0 CIR transform as a signed-correlation reference.
            for rho,target in [(-.6,18.0739122312),(.6,24.3341627958)]:
                pp=(*pars[:4],rho)
                _,r=native(exe,t,q,sigma,pp,[(1,1.)],grid)
                data=r[0]
                hwp=float(data["hw_variance"])
                assert int(data["cir_status"])==0,data
                assert abs(hwp-target)<3e-7
                assert abs(hwp-black(f,f,disc,sigma**2*t+var+2*rho*sigma*vm*j1,1))<3e-7
                writer.writerow(["seven_year_signed_unbenchmarked_cir",rho,1,1.,data["cir"],"",hwp,
                                 data["hw_diffusion"],data["cir_minus_hw_variance"],"",""])
                sys.stdout.flush()


if __name__=="__main__":
    main()
