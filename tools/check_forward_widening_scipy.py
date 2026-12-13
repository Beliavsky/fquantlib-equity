"""Optional independent HiGHS oracle, with explicit calls AND puts."""
import csv
from datetime import date,timedelta
from pathlib import Path
import tempfile
import numpy as np
from scipy.optimize import linprog
from test_european_parity_chain import ARGS, HEAD, invoke


def oracle(k,d,marks):
    # Variables: undiscounted forward, calls, puts, widening.
    n = len(k)
    nv = 2*n+2
    eq = np.zeros((n,nv))
    a,b = [],[]
    def row(values,rhs):
        v = np.zeros(nv)
        for j,val in values:
            v[j] += val
        a.append(v)
        b.append(rhs)
    for j,(strike,quotes) in enumerate(zip(k,marks,strict=True)):
        c,p = j+1,n+j+1
        eq[j,[0,c,p]] = (-1,1,-1)
        row([(c,1),(0,-1)],0)
        row([(p,1)],strike)
        cb,ca,pb,pa = quotes/d
        row([(c,-1),(-1,-1)],-cb)
        row([(c,1),(-1,-1)],ca)
        row([(p,-1),(-1,-1)],-pb)
        row([(p,1),(-1,-1)],pa)
        if j == n-1:
            continue
        dx = k[j+1]-strike
        prev = strike-(k[j-1] if j else 0)
        row([(c+1,1),(c,-1)],0)
        row([(c+1,-1),(c,1)],dx)
        row([(c,1/prev+1/dx),(c-1,-1/prev),(c+1,-1/dx)],0)
    args = dict(A_ub=a,b_ub=b,A_eq=eq,b_eq=-k,method="highs")
    obj = np.zeros(nv)
    obj[-1] = 1
    fit = linprog(obj,**args)
    assert fit.success,fit.message
    widen = fit.x[-1]
    args["bounds"] = [(0,None)]*(nv-1)+[(widen,widen)]
    obj[-1] = 0
    obj[0] = 1
    lo = linprog(obj,**args)
    hi = linprog(-obj,**args)
    assert lo.success and hi.success,(lo.message,hi.message)
    return widen*d,lo.x[0],hi.x[0]


def main():
    rng = np.random.default_rng(91246)
    inputs,discounts,expected = [],[],[]
    for i in range(144):
        n = int(rng.integers(2,19))
        f = rng.uniform(40,190)
        scale,d = 10**rng.uniform(-1,1),rng.uniform(.76,1.23)
        k = np.sort(rng.uniform(.5*f,1.5*f,n))*scale
        states = f*scale*np.array([.4,.72,1.,1.28,1.6])
        call = d*np.maximum(states[None,:]-k[:,None],0).mean(axis=1)
        put = d*np.maximum(k[:,None]-states[None,:],0).mean(axis=1)
        if i%3:
            j = n//2
            call[j] += .10*f*d*scale
            if i%3 == 1:
                put[j] += .10*f*d*scale
        width = rng.uniform(.0001,.007,(4,n))*f*d*scale
        marks = np.column_stack([np.maximum(0,call-width[0]),call+width[1],
                                 np.maximum(0,put-width[2]),put+width[3]])
        if i%7 == 0:
            marks[0] = [call[0],call[0],put[0],put[0]]
        day = str(date(2024,3,1)+timedelta(days=i))
        discounts.append([day,d])
        expected.append(oracle(k,d,marks))
        inputs.extend([[day,"E",strike,*r] for strike,r in zip(k,marks,strict=True)])
    with tempfile.TemporaryDirectory() as temp:
        path,rates = Path(temp)/"pair.csv",Path(temp)/"rates.csv"
        with path.open("w",newline="") as stream:
            stream.write(HEAD)
            csv.writer(stream).writerows(inputs)
        with rates.open("w",newline="") as stream:
            stream.write("date,discount\n")
            csv.writer(stream).writerows(discounts)
        actual,_ = invoke("european_parity_chain",path,rates,*ARGS,"--forward-widening")
    worst = [0.,0.,0.]
    positive = disjoint = 0
    for r,e in zip(actual,expected,strict=True):
        assert r["status"] == "ok",(r,e)
        positive += e[0] > 1e-8
        disjoint += r["parity_status"] == "no_parity_overlap"
        for j,(key,value) in enumerate(zip(("minimum_widening","widened_forward_lower","widened_forward_upper"),e)):
            error = abs(float(r[key])-value)/max(1,abs(value))
            worst[j] = max(worst[j],error)
            assert error < 2e-8,(r,e)
    print(f"HiGHS widening oracle: {len(actual)} expiries, {positive} with widening, {disjoint} disjoint parity; "
          f"max scaled widening error {worst[0]:.3g}, endpoint error {max(worst[1:]):.3g}.")


if __name__ == "__main__":
    main()
