"""Independent normal quadrature for a single early decision, over 2 or 3 steps."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from scipy.integrate import quad
from scipy.special import ndtr


def native(exe,n,p,k,sides,df,qdf):
    with tempfile.TemporaryDirectory() as folder:
        file=Path(folder)/"panel.txt"
        file.write_text(
            f"{len(k)} {n} 1 100 {df:.17g} {qdf:.17g} 262144 512 131072\n"
            +" ".join(map(str,p))+"\n"
            +"".join(f"{side} {strike}\n" for strike,side in zip(k,sides,strict=True)),
            encoding="ascii",
        )
        rows=list(csv.DictReader(subprocess.check_output([exe,str(file)],text=True).splitlines()))
    assert len(rows)==len(k) and all(int(r["status"])==0 for r in rows),rows
    return rows


def exact(n,p,k,side,df,qdf):
    h,omega,a,b,g,lam=p
    carry=math.log(qdf/df)/n
    step_df=df**(1/n)
    sign=1 if side=="C" else -1

    def normal_average(fn,tol):
        def weighted(z):
            return fn(z)*math.exp(-z*z/2)/math.sqrt(2*math.pi)
        return quad(weighted,-12,lam,epsabs=tol,limit=200)[0]+quad(weighted,lam,12,epsabs=tol,limit=200)[0]

    def advance(s,v,z):
        u=z-lam
        return s*math.exp(carry-v/2+math.sqrt(v)*z),omega+(b+(a+g*(u<0))*u*u)*v

    def last(s,v):
        f=s*math.exp(carry)
        d1=(math.log(f/k)+v/2)/math.sqrt(v)
        d2=d1-math.sqrt(v)
        return step_df*sign*(f*ndtr(sign*d1)-k*ndtr(sign*d2))

    def values(z):
        s,v=advance(100,h,z)
        ex=max(0.,sign*(s-k))
        if n==2:
            continuation=last(s,v)
        else:
            continuation=step_df*normal_average(lambda w:last(*advance(s,v,w)),2e-11)
        return continuation,max(0.,ex-continuation)

    e=step_df*normal_average(lambda z:values(z)[0],1e-9)
    gain=step_df*normal_average(lambda z:values(z)[1],1e-9)
    return e+gain,gain


def main():
    exe=str(Path(sys.argv[1]).resolve())
    p=(.0025,2e-5,.12,.72,.22,.1)
    cases=[(2,.970,.963,[92.,97.,100.,100.,103.,108.],list("CCP CPP".replace(" ",""))),
           (3,.950,.955,[92.,98.,102.,108.],list("CCPP"))]
    print("steps,side,strike,policy_price,exact_price,gap,price_se,policy_premium,exact_premium,premium_se")
    for n,df,qdf,k,sides in cases:
        for strike,side,row in zip(k,sides,native(exe,n,p,k,sides,df,qdf),strict=True):
            ref,rg=exact(n,p,strike,side,df,qdf)
            pr,se,g,gs=map(float,(row["price"],row["standard_error"],row["premium"],row["premium_se"]))
            assert abs(pr-ref) < 5*se+0.012*(n==3)+1e-9, (row,ref)
            if n==2:
                assert int(row["training_pairs"])==0
                assert abs(g-rg) < 5*gs+1e-9,(row,rg)
            else:
                assert int(row["training_pairs"])==131072 and int(row["fit_rank"])==6
                # Out-of-sample policy may be suboptimal; sampling noise is not policy error.
                assert g-rg < 5*gs+1e-9, (row,rg)
                assert rg-g < 5*gs+.012,(row,rg)
            print(f"{n},{side},{strike:g},{pr:.9f},{ref:.9f},{pr-ref:.9f},{se:.9f},{g:.9f},{rg:.9f},{gs:.9f}",flush=True)


if __name__=="__main__":
    main()
