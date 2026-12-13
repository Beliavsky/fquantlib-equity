"""Independent CIR reference at signed stock/rate correlation.

Fourier-transform log stock before time stepping. This leaves a complex
one-dimensional rate PDE instead of a two-dimensional split option grid.
"""
from concurrent.futures import ThreadPoolExecutor
import csv
import math
import os
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import solve_banded
from scipy.interpolate import CubicSpline

from check_cir_hw_compare import native, reference_match, cir_price


def rate_modes(t, sigma, p, modes, nodes, steps, rmax):
    r0, kappa, mean, eta, rho = p
    a = np.linspace(0., 1., nodes+1)
    r = rmax*a**1.55
    h1,h2 = np.diff(r)[:-1],np.diff(r)[1:]
    d1_l,d1_r = -h2/(h1*(h1+h2)),h1/(h2*(h1+h2))
    d2_l,d2_r = 2/(h1*(h1+h2)),2/(h2*(h1+h2))
    diff = .5*eta**2*r
    z_r = rho*sigma*eta*np.sqrt(r)
    dr = kappa*(mean-r)
    dt = t/steps
    out = np.empty(len(modes), dtype=complex)
    for j,z in enumerate(modes):
        conv = dr+z*z_r
        l = np.empty(nodes+1, complex)
        u = np.empty_like(l)
        l[1:-1] = diff[1:-1]*d2_l+conv[1:-1]*d1_l
        u[1:-1] = diff[1:-1]*d2_r+conv[1:-1]*d1_r
        # At zero diffusion vanishes and the characteristic enters. At
        # the remote rate cap use the first-order generator on the inward
        # node and check sensitivity by moving the cap.
        l[0],u[0] = 0,conv[0]/r[1]
        l[-1],u[-1] = -conv[-1]/(r[-1]-r[-2]),0
        d = (z-1)*r-l-u
        mat = np.zeros((3,nodes+1),complex)
        mat[0,1:] = -.5*dt*u[:-1]
        mat[1,:] = 1-.5*dt*d
        mat[2,:-1] = -.5*dt*l[1:]
        rhs_l,rhs_u,rhs_d = .5*dt*l[1:],.5*dt*u[:-1],1+.5*dt*d
        y = np.ones(nodes+1,complex)
        for _ in range(steps):
            rhs = rhs_d*y
            rhs[:-1] += rhs_u*y[1:]
            rhs[1:] += rhs_l*y[:-1]
            y = solve_banded((1,1),mat,rhs,overwrite_b=True,check_finite=False)
        out[j] = CubicSpline(r,y)(r0)
    return out


def reference(t,q,vol,p,opts,grid,alpha):
    df,_ = reference_match(t,p)
    prepaid = 100*math.exp(-q*t)
    r_nodes, steps, rmax, modes, u_max = grid
    u = np.linspace(0,u_max,modes+1)
    z = 1+alpha+1j*u
    f = rate_modes(t,vol,p,np.r_[0.,1.,z],r_nodes,steps,rmax)
    if abs(f[0]-df)>6e-6 or abs(f[1]-1)>1e-9:
        raise ArithmeticError(f"bad bond or stock moment: {f[:2]}, expected {df}, 1")
    kernel = f[2:]*np.exp(z*math.log(df)+.5*vol**2*t*(z*z-z))/(df*(z-1)*z)
    prices = []
    for side,ratio in opts:
        logk = math.log(ratio)
        integral = simpson((np.exp(-1j*u*logk)*kernel).real,x=u)
        call = prepaid*math.exp(-alpha*logk)*integral/math.pi
        prices.append(call if side==1 else call+prepaid*(ratio-1))
    return np.array(prices)


def main():
    exe = str(Path(sys.argv[1]).resolve())
    opts = [(-1,.7),(-1,.85),(1,1.),(1,1.3),(1,1.6)]
    cases = [("7y_non_feller",7.,.22,(.025,.25,.04,.20),(720,220,780,1),(300,300,1.20,240,28)),
             ("2y_feller",2.,.24,(.035,.7,.045,.14),(480,126,460,1),(250,220,.76,240,40))]
    q = .015
    out = csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(["panel","rho","side","strike_ratio","cir_native","cir_reference","cir_grid_error",
                  "reference_refinement","hw_variance_match","cir_minus_hw"])
    def panel(spec):
        label,t,vol,pars,native_grid,ref_grid,rho=spec
        p=(*pars,rho)
        n,m,rmax,nf,umax = ref_grid
        # Coarse comparison moves the rate cap and refines both grids,
        # as well as using a different damping constant.
        coarse = reference(t,q,vol,p,opts,(2*n//3,2*m//3,rmax*.85,2*(nf//3),umax),.82)
        fine = reference(t,q,vol,p,opts,ref_grid,.95)
        if rho==0:
            df,_=reference_match(t,p)
            f=100*math.exp(-q*t)/df
            exact = [cir_price(100,t,q,vol,p,f,df,k,s) for s,k in opts]
            assert max(abs(fine-exact))<.00035,(label,fine,exact)
        _,rows = native(exe,t,q,vol,p,opts,native_grid)
        results = []
        for (side,k),row,x,y in zip(opts,rows,coarse,fine,strict=True):
            assert int(row["cir_status"])==0 and int(row["hw_variance_status"])==0,row
            price=float(row["cir"])
            hw=float(row["hw_variance"])
            results.append([label,rho,side,k,price,y,price-y,y-x,hw,y-hw])
            assert abs(y-x)<.004,(label,rho,k,x,y)
            assert abs(price-y)<.004,(label,rho,k,price,y)
        return results

    panels = [(*case,rho) for case in cases for rho in (-.6,0.,.6)]
    with ThreadPoolExecutor(max_workers=int(os.environ.get("CIR_BENCH_JOBS","1"))) as pool:
        for rows in pool.map(panel, panels):
            out.writerows(rows)
            sys.stdout.flush()



if __name__=="__main__":
    main()
