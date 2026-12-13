"""Generate Bermudan VG term-structure witnesses using independent density integration."""
from math import exp, log
from pathlib import Path

from generate_vg_bermudan_reference import grid_oracle_factors, one_date_factors


def factors(days,rates):
    out = [1.]
    for before,after,r in zip(days,days[1:],rates):
        out.append(out[-1]*exp(-r*(after-before)/365))
    return out


if __name__ == "__main__":
    model = .22,.21,-.28
    root = Path(__file__).resolve().parents[1]/"fixtures"
    lines = ["side,strike,day,expiry,rf_ex,rf_exp,yf_ex,yf_exp,european,bermudan,boundary"]
    for side,strikes in ((-1,(100,112)),(1,(85,100))):
        for k in strikes:
            for front_r,front_q in ((.06,.035),(.11,.055),(.01,.01)):
                mid,u = 182,182/365
                c = exp(-front_r*u),exp(-.06),exp(-front_q*u),exp(-.035)
                ref = one_date_factors(side,100,k,u,1,*c,*model)
                print(side,k,front_r,front_q,ref,flush=True)
                lines.append(",".join(map(str,(side,k,mid,365,*c,*ref))))
    (root/"vg_dated_one_date.csv").write_text("\n".join(lines)+"\n")
    days = [0,91,182,273,364]
    times = [d/365 for d in days]
    rf = factors(days,[.01,.105,-.025,.16])
    yf = factors(days,[.01,.10,.04,.025])
    lines = ["side,strike,bermudan"]
    for side,k in [(1,85),(1,100),(1,120),(-1,85),(-1,100),(-1,120)]:
        args = (side,log(100/k),times,rf,yf,*model)
        coarse = k*grid_oracle_factors(*args,1/1800)
        fine = k*grid_oracle_factors(*args,1/3600)
        assert abs(coarse-fine)<3e-5,(coarse,fine)
        lines.append(",".join(map(str,(side,k,fine))))
    (root/"vg_dated_quarterly.csv").write_text("\n".join(lines)+"\n")
