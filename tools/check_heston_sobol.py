#!/usr/bin/env python3
"""Verify QuantLib's Burley words/bridge and compare native Heston strips at matched CPU time."""
import argparse
import io
import json
import subprocess
from pathlib import Path
import numpy as np
import QuantLib as ql
from scipy.special import ndtri


def run(exe, stdin):
    return subprocess.run([exe],input=stdin,text=True,capture_output=True,check=True).stdout


def verify_generator(exe):
    rng=ql.SobolRsg.JoeKuoD7
    words=0
    for n in (1,6,32,126,512):
        for seed in (7,43,2227,2147483649):
            q=ql.Burley2020SobolRsg(n,42,rng,seed)
            ref=np.array([list(q.nextInt32Sequence()) for _ in range(67)],dtype=np.int64)
            raw=np.loadtxt(io.StringIO(run(exe,f'{n} 67 {seed} 0\n')),dtype=np.int64,ndmin=2)
            assert np.array_equal(raw,ref),(n,seed,raw.shape)
            words+=raw.size

    bridge_rows=0
    worst=0.
    for ns in (1,2,5,17,48,99,256):
        q=ql.Burley2020SobolRsg(2*ns,42,rng,43)
        br=ql.BrownianBridge(ns)
        raw=np.loadtxt(io.StringIO(run(exe,f'{ns*2} 23 43 {ns}\n')),ndmin=2)
        for row in raw:
            w=np.array(list(q.nextInt32Sequence()),dtype=np.float64)
            z=ndtri((w+.5)/2**32)
            result=np.empty(2*ns)
            for factor in (0,1):
                result[factor::2]=br.transform(z[factor::2].tolist())
            worst=max(worst,float(max(abs(row-result))))
        bridge_rows+=raw.size
    assert worst<5.e-13,worst
    return dict(quantlib=ql.__version__,matched_words=words,bridge_coordinates=bridge_rows,
                max_abs_bridge_error=worst)


def evaluation(exe, name, model, t, steps, paths, mode, seed, reps=16):
    strikes=np.linspace(70,130,21)
    sides=np.tile([1,-1],len(strikes))
    k=np.repeat(strikes,2)
    inp=[len(k),paths,steps,reps,seed,mode,100,t,.04,.01,*model]
    rows=run(exe,' '.join(map(str,inp))+'\n'+''.join(f'{s} {strike:.17g}\n' for s,strike in zip(sides,k))).splitlines()
    elapsed=float(rows[0].split()[1])
    a=np.loadtxt(io.StringIO('\n'.join(rows[2:])),ndmin=2)
    assert np.all(a[:,:2]==0),(name,mode,steps,paths,a)
    truth=a[:,5]
    ctr=a[:,3]
    se=a[:,4]
    dis=a[:,6:]
    assert np.max(abs(dis.mean(1)-ctr))<1.e-12
    assert np.max(abs(dis.std(1,ddof=1)/np.sqrt(reps)-se))<1.e-12
    otm=(sides*(100*np.exp(.03*t)-k)<=0)
    def rmse(x):
        return float(np.sqrt(np.mean(x*x)))
    metrics=dict(sec=elapsed,paths_per_replicate=paths,replicates=reps,steps=steps,mode=mode,
        strip_standard_error_rms=rmse(se),otm_standard_error_rms=rmse(se[otm]),
        strip_price_error_rms=rmse(ctr-truth),otm_price_error_rms=rmse((ctr-truth)[otm]),
        strip_price_max_abs=float(max(abs(ctr-truth))),replicate_strip_rmse=rmse(dis-truth[:,None]),
        signed_atm_call_error=float(ctr[20]-truth[20]),atm_call_standard_error=float(se[20]))
    return metrics,ctr


def benchmark(exe):
    out=[]
    for name,t,steps,model in [
            ('one_year',1.,32,[.04,1.2,.04,.55,-.65]),
            ('high_vol_of_vol',1.,48,[.04,1.,.03,.9,-.8]),
            ('one_month',30/365,24,[.04,1.2,.04,.55,-.65])]:
        paths=8192
        sd,ctr=evaluation(exe,name,model,t,steps,paths,2,1771)
        direct,_=evaluation(exe,name,model,t,steps,paths,1,1771)
        same,_=evaluation(exe,name,model,t,steps,paths,0,1771)
        # Rescale baseline paths using measured CPU time; actual timings
        # are recorded, and one correction is allowed for CPU drift.
        target=max(2,round(paths*sd['sec']/same['sec']))
        matched,_=evaluation(exe,name,model,t,steps,target,0,1771)
        ratio=sd['sec']/matched['sec']
        if not .94<=ratio<=1.06:
            target=max(2,round(target*ratio))
            matched,_=evaluation(exe,name,model,t,steps,target,0,1771)
        fine,fine_prices=evaluation(exe,name,model,t,steps*2,paths,2,22001)
        out.append(dict(scenario=name,rows=42,sobol_bridge=sd,sobol_chronological=direct,
                        philox_same_paths=same,philox_matched_time=matched,
                        philox_to_bridge_strip_se=matched['strip_standard_error_rms']/sd['strip_standard_error_rms'],
                        philox_to_bridge_otm_se=matched['otm_standard_error_rms']/sd['otm_standard_error_rms'],
                        bridge_refined_steps=fine,coarse_fine_rms=float(np.sqrt(np.mean((fine_prices-ctr)**2)))))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('strip_cli')
    p.add_argument('word_driver')
    p.add_argument('--output',type=Path,default=Path('benchmarks/heston_sobol.json'))
    a=p.parse_args()
    report=dict(generator=verify_generator(str(Path(a.word_driver).resolve())),
                benchmark=benchmark(str(Path(a.strip_cli).resolve())))
    a.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
