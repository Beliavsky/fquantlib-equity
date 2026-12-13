"""Independent European VG oracle: damped Fourier call inversion (SciPy/NumPy)."""
from pathlib import Path
from math import sqrt,pi

import numpy as np
from scipy.integrate import simpson


def dual(model):
    sigma,nu,theta=model
    d=1-nu*(theta+sigma*sigma/2)
    return sigma/sqrt(d),nu,-(theta+sigma*sigma)/d


def strip(model, t, spot, rf, yf, strike, side, damping=.9, limit=4096, spacing=1/64):
    sigma,nu,theta=model
    u=np.linspace(0,limit,round(limit/spacing)+1)
    z=damping+1+1j*u
    d=1-nu*(theta+.5*sigma*sigma)
    if 1-nu*theta*z[0].real-.5*nu*sigma*sigma*z[0].real**2<=0:
        raise ValueError("Fourier damping moment does not exist")
    log_m=t/nu*(z*np.log(d)-np.log(1-nu*theta*z-.5*nu*sigma*sigma*z*z))
    kernel=np.exp(log_m)/((damping+1j*u)*(damping+1+1j*u))
    f=spot*yf/rf
    k=np.asarray(strike)/f
    calls=rf*f*np.exp(-damping*np.log(k))/pi*simpson(
        np.real(kernel[None,:]*np.exp(-1j*np.log(k[:,None])*u[None,:])),x=u,axis=1)
    return calls-np.where(np.asarray(side)==-1,rf*(f-np.asarray(strike)),0)


def panel(path,model,curved):
    lines=["3 1 3",".05 .025 -.65",".60 .85 .55",".15 .40 .10",".24 .10 -.25",
           ".19475311906146447 .55 -.05901863327586788"]
    rights=(-1,-1,1,1,1)
    for i,t in enumerate((.25,.5,1.,2.)):
        spot=100
        rf,yf=(np.exp(-.044*t-.001*t*t),np.exp(-.012*t+.0017*t*t)) if curved else (1.,1.)
        f=spot*yf/rf
        ks=f*np.array([.9,.95,1.,1.05,1.1])
        base=strip(model,t,spot,rf,yf,ks,rights)
        alternate=strip(model,t,spot,rf,yf,ks,rights,damping=1.25,limit=8192,spacing=1/64)
        if np.max(np.abs(base-alternate))>2e-7:
            raise RuntimeError("Insufficient Fourier resolution")
        lines.append(f"5 {spot} {t} {rf:.17g} {yf:.17g}")
        for side,k,value in zip(rights,ks,alternate):
            w=(.8 if side==-1 else 1.25) if curved else 1.
            lines.append(f"{side} {k:.17g} {value:.17g} {w:.17g}")
    path.write_text("\n".join(lines)+"\n")


if __name__=="__main__":
    root=Path(__file__).resolve().parents[1]/"fixtures"
    a=(.18,.22,-.12)
    b=dual(a)
    for curved in (False,True):
        panel(root/("vg_calibration_curved.txt" if curved else "vg_calibration_strip.txt"),a,curved)
    rows=["maturity,atm_model_a,atm_model_b,otm_model_a,otm_model_b"]
    for t in (.5,1.,2.):
        pa=strip(a,t,100,1,1,[100,110],[1,1])
        pb=strip(b,t,100,1,1,[100,110],[1,1])
        assert abs(pa[0]-pb[0])<2e-8
        rows.append(f"{t},{pa[0]:.17g},{pb[0]:.17g},{pa[1]:.17g},{pb[1]:.17g}")
    (root/"vg_calibration_dual.csv").write_text("\n".join(rows)+"\n")
