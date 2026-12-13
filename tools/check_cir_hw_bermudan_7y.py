"""Deterministic Gaussian quadrature for the three-date Hull–White example."""
import csv
from io import StringIO
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.ndimage import map_coordinates, spline_filter
from scipy.special import ndtr, roots_hermitenorm

from check_cir_hw_compare import reference_match


def reference(side,k,rho,nx,nr,order):
    t,q,sig=7.,.015,.22
    past=(1.75,3.5,5.25)
    p=(.025,.25,.04,.20,rho)
    a=p[1]
    df,var=reference_match(t,p)
    def kernel(u):
        return -math.expm1(-a*u)/a
    def m1(u):
        return quad(kernel,0,u)[0]
    def m2(u):
        return quad(lambda v:kernel(v)**2,0,u)[0]
    eta=math.sqrt(var/m2(t))
    def coeff(i,j):
        h=j-i
        b=kernel(h)
        dfi,dfj=(reference_match(v,p)[0] if v>0 else 1. for v in (i,j))
        lphi=math.log(dfi/dfj)+.5*eta**2*(m2(j)-m2(i))
        vi=eta**2*m2(h)
        cx=.5*eta**2*b*b
        cs=vi+sig*rho*eta*m1(h)
        sr=eta*math.sqrt(kernel(2*h)/2)
        v=h*sig**2+vi+2*rho*sig*eta*m1(h)
        cv=(cx+rho*sig*eta*b)/sr
        return b,math.exp(-a*h),lphi,vi,cx,cs,sr,v,cv
    lx=np.linspace(-3.5,3.5,nx)
    rate=np.linspace(-.33,.33,nr)
    x=lx[:,None]+np.zeros((1,nr))
    r=rate[None,:]+np.zeros((nx,1))
    nodes,w=roots_hermitenorm(order)
    w/=math.sqrt(2*math.pi)
    z1=np.repeat(nodes,order); z2=np.tile(nodes,order)
    wg=np.repeat(w,order)*np.tile(w,order)
    def propagate(i,j,xx,rr,data):
        b,decay,lphi,vi,cx,cs,sr,v,cv=coeff(i,j)
        vals=np.empty(xx.size)
        for start in range(0,xx.size,256):
            part=slice(start,start+256)
            rc=rr[part,None]
            xm=xx[part,None]
            rd=rc*decay-cx+sr*z1
            sd=xm+lphi+b*rc-(q+.5*sig**2)*(j-i)-cs+cv*z1+math.sqrt(max(0.,v-cv**2))*z2
            loc=[(sd-lx[0])/(lx[1]-lx[0]),(rd-rate[0])/(rate[1]-rate[0])]
            inter=map_coordinates(data,loc,order=3,mode="nearest",prefilter=False)
            vals[part]=np.exp(-lphi-b*rc[:,0]+.5*vi)*(np.maximum(0.,inter)@wg)
        return vals.reshape(() if xx.size==1 else (nx,nr))
    pm=np.zeros_like(x)
    for index in range(len(past)-1,-1,-1):
        day=past[index]
        if index<len(past)-1:
            pm=propagate(day,past[index+1],x.ravel(),r.ravel(),spline_filter(pm,mode="nearest"))
        b,_,lphi,vi,_,_,_,v,_=coeff(day,t)
        d=np.exp(-lphi-b*r+.5*vi)
        s=100*np.exp(x)
        f=s*np.exp(-q*(t-day))/d
        wv=math.sqrt(v)
        d1=np.log(f/k)/wv+wv/2
        european=d*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-wv)))
        gap=np.maximum(0.,side*(s-k))-european
        pm=np.maximum(gap,pm)
    return float(propagate(0.,past[0],np.array([0.]),np.array([0.]),spline_filter(pm,mode="nearest")))


def main():
    # Existing demo outputs can be supplied to avoid repeating the native solves.
    out=csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(["rho","side","strike","cir_grid","hw_native_gaussian","hw_lsm","hw_se","hw_gaussian","hw_gaussian_refinement"])
    for j,rho in enumerate((-.6,.6)):
        lines=Path(sys.argv[j+1]).read_text().splitlines()
        rows=list(csv.DictReader(StringIO("\n".join(line for line in lines if not line.startswith("#")))))
        for row in rows[1:]:
            side=int(row["side"])
            k=float(row["strike"])
            a=reference(side,k,rho,241,81,28)
            b=reference(side,k,rho,321,101,40)
            c=float(row["hw_premium"])
            lsm=float(row["hw_lsm_premium"])
            se=float(row["hw_se"])
            out.writerow([rho,side,k,row["cir_premium"],c,lsm,se,b,b-a])
            sys.stdout.flush()
            assert abs(b-a)<.02,(rho,side,a,b)
            assert int(row["hw_grid_used"])==1
            assert abs(c-b)<.015,(rho,side,c,b)


if __name__=="__main__":
    main()
