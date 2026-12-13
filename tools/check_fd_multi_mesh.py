"""Compare the mesher with QuantLib, SciPy, and native FD strip references."""
import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr


def command(exe, args, data):
    return subprocess.run([exe, *args], input=data, text=True,
                          capture_output=True, check=True).stdout


def check_nodes(exe, qlexe):
    worst_quad = worst_ql = 0
    count = 0
    for n, width, pts in [(64, .7, [-.2, .15, .35]),
                          (128, 1.2, [-.8, -.4, .02, .65, .9]),
                          (192, .28, [-.278, -.01, .04, .272]),
                          (384, 3, [-2.7, -.8, .8, 1.7, 2.8])]:
        dens = lambda z: np.sqrt(np.sum(1 / ((.1*width)**2 + (z-np.array([0, *pts]))**2)))
        b = ' '.join(map(str, pts)) + '\n'
        for pin in (0, 1):
            x = np.fromstring(command(exe, ['nodes'], f'{n} {width} {len(pts)} {pin}\n'+b), sep=' ')
            assert len(x) == n+1 and x[0] == -width and x[-1] == width
            assert min(np.diff(x)) > width/(8*n)
            if pin:
                assert x[n//2] == 0
            ranges = [(0, n)] if not pin else [(0, n//2), (n//2, n)]
            for start, stop in ranges:
                lo = x[start]
                m = quad(dens, lo, x[stop], epsabs=1e-12, epsrel=1e-12)[0]
                for i in range(start, stop+1):
                    u = quad(dens, lo, x[i], epsabs=1e-12, epsrel=1e-12)[0]/m
                    worst_quad = max(worst_quad, abs(u - (i-start)/(stop-start)))
            count += len(x)
            if not pin and qlexe:
                ql = np.fromstring(command(qlexe, [], f'{n} {width} {len(pts)}\n'+b), sep=' ')
                assert len(ql) == len(x)
                worst_ql = max(worst_ql, max(abs(x-ql)))
    assert worst_quad < 1e-12
    if qlexe:
        assert worst_ql < 2e-9
    return dict(scipy_node_count=count, max_mass_fraction_difference=worst_quad,
                quantlib_node_count=count//2 if qlexe else 0,
                max_quantlib_node_difference=worst_ql if qlexe else None)


def price(exe, pairs, t, r, q, v, early, cash, nx, nt, anchors, reps):
    data = f'{len(pairs)} {nx} {nt} {reps} 1 {early} {len(cash)} {len(anchors)} 100 {t} {r} {q} {v}\n'
    data += ''.join(f'{t} {a}\n' for t, a in cash)
    if anchors:
        data += ' '.join(map(str, anchors)) + '\n'
    data += ''.join(f'{side} {k}\n' for side, k in pairs)
    time, *rows = command(exe, [], data).splitlines()
    vals = []
    for line in rows:
        status, _, p, d, g, _ = line.split()
        assert int(status) == 0, line
        vals.append([float(p), float(d), float(g)])
    assert len(vals) == len(pairs)
    return np.array(vals), float(time.split()[1])


def black(pairs, t, r, q, v):
    side, k = np.array(pairs).T
    sd = v*np.sqrt(t)
    d1 = (np.log(100/k)+(r-q+v*v/2)*t)/sd
    d2 = d1-sd
    dfq, dfr = np.exp(-q*t), np.exp(-r*t)
    return np.array([side*(100*dfq*ndtr(side*d1)-k*dfr*ndtr(side*d2)),
                     side*dfq*ndtr(side*d1),
                     dfq*np.exp(-d1*d1/2)/(np.sqrt(2*np.pi)*100*sd)]).T


def strips(exe):
    specs = [
        ('European 7d wide strip',7,.04,.01,.30,0,[],list(range(80,122,2)),[90,96,104,110]),
        ('European 30d downside strip',30,.04,.01,.23,0,[],list(range(65,107,2)),[82,90,98]),
        ('American 30d one cash event',30,.05,.015,.25,1,[(14,4)],list(range(80,122,2)),[88,94,106,112]),
    ]
    output = []
    for name, days, r, q, vol, am, cash, ks, anchors in specs:
        t=days/365
        cash=[(d/365,a) for d,a in cash]
        pairs = [(side, k) for side in (-1,1) for k in ks]
        ref_kw = (exe,pairs,t,r,q,vol,am,cash)
        uncertainty = None
        if am:
            ref,_ = price(*ref_kw, 1536, 1024, [], 1)
            ref_alt,_ = price(*ref_kw,1536,1024,anchors,1)
            uncertainty=maxima(ref-ref_alt)
        else:
            ref=black(pairs,t,r,q,vol)
        rows = []
        for nx in (64,96,128,192,384):
            # Hold temporal scheme and resolution fixed while changing the mesh.
            a, ta = price(*ref_kw,nx,192,[],4)
            b, tb = price(*ref_kw,nx,192,anchors,4)
            row=dict(intervals=nx,baseline=maxima(a-ref),multi=maxima(b-ref),
                     baseline_seconds=ta,multi_seconds=tb)
            if am:
                row.update(multi_reference_baseline=maxima(a-ref_alt),multi_reference_multi=maxima(b-ref_alt))
            rows.append(row)
        output.append(dict(case=name,contract_count=len(pairs),anchors=anchors,time_steps=192,
                           american_fine_grid_mesh_disagreement=uncertainty,rows=rows))
    return output


def maxima(diff):
    return dict(zip(('price','delta','gamma'),map(float,np.max(abs(diff),axis=0))))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native')
    p.add_argument('--quantlib')
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    result=dict(nodes=check_nodes(args.native,args.quantlib),strips=strips(args.native))
    report=json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(report,encoding='utf-8')
    print(report,end='')
