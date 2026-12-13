#!/usr/bin/env python3
"""Exercise the replay and snapshot adapter on a synthetic timestamped tape."""
import argparse
import csv
import io
import json
import math
import subprocess
import sys
import tempfile
from decimal import Decimal
from pathlib import Path
from prepare_brm_snapshot import HEADER, snapshot

ROOT = Path(__file__).resolve().parent.parent
ASOF='2026-12-09T15:00:00.000000000Z'
NEAR,NEXT,FIXING='2027-02','2027-03','2026-12-29'
GOOD='2026-12-09T14:59:50.000000001Z'
NEW='2026-12-09T14:59:57.000000001Z'
OLD='2026-12-09T14:58:50Z'
FUTURE='2026-12-09T15:00:00.000000001Z'
DF=math.exp(-.04*21/365)


def tape():
    def record(k, b, a, ts, seq, prod='BRM', side='C', month='',size=2):
        if prod=='BRM':
            return [prod,'',NEAR,NEXT,FIXING,side,k,ts,seq,b,a,size,size]
        return [prod,month,'','','','','',ts,seq,b,a,size,size]
    rows=[
        record('',71,71.1,OLD,1,'BRN',month=NEAR),
        record('',72.64,72.66,NEW,3,'BRN',month=NEXT),
        record('',72.29,72.31,NEW,2,'BRN',month=NEAR),
        record('',75,75.1,FUTURE,4,'BRN',month=NEAR),
        record('',71,71.1,GOOD,1,'BRN',month='2027-04'),
        record('1.05',0,.01,OLD,1),
        record('1.25',0,.01,GOOD,1),
        record('1.25','','',NEW,2,size=0),
        record('-.35',.35,.36,FUTURE,3),
    ]
    lines=(ROOT/'fixtures/brent_brm_synthetic.csv').read_text().splitlines()
    for row in csv.DictReader(lines[2:]):
        rows.append(record(row['strike'],row['bid'],row['ask'],GOOD,2,side=row['side']))
    out=io.StringIO()
    w=csv.writer(out,lineterminator='\n')
    w.writerow(HEADER)
    w.writerows(rows)
    return out.getvalue()


def price(cp,f,k,vol):
    sd=vol*math.sqrt(20/365)
    z=(f-k)/sd
    return DF*(cp*(f-k)*.5*math.erfc(-cp*z/math.sqrt(2))+
               sd*math.exp(-z*z/2)/math.sqrt(2*math.pi))


def run(path, exe, n=2):
    raw=subprocess.run([exe,str(path),'--train-strikes='+str(n)],check=True,text=True,capture_output=True)
    lines=raw.stdout.splitlines()
    return next(csv.DictReader(lines[:2])),list(csv.DictReader(lines[2:]))


def verify(exe):
    input_path=ROOT/'fixtures/brm_replay_events_synthetic.csv'
    assert input_path.read_text()==tape()
    parsed=list(csv.DictReader(io.StringIO(tape())))
    try:
        snapshot([x for x in parsed if x['delivery_month']!=NEXT],ASOF,NEAR,NEXT,FIXING,Decimal(60))
    except ValueError as e:
        assert '2027-03' in str(e)
    else:
        raise AssertionError('missing futures leg was accepted')
    # At the same timestamp a higher sequence invalidates the book.
    c=dict(parsed[-1],bid='',ask='',bid_size='0',ask_size='0',sequence='3')
    _,opts,_=snapshot(parsed+[c],ASOF,NEAR,NEXT,FIXING,Decimal(60))
    assert len(opts)==13
    with tempfile.TemporaryDirectory() as d:
        base=Path(d)
        out=base/'panel.csv'
        audit=base/'audit.json'
        subprocess.run([sys.executable,str(ROOT/'tools/prepare_brm_snapshot.py'),
                        str(input_path),str(out),'--audit',str(audit),'--source','SYNTHETIC',
                        '--as-of',ASOF,'--near-month',NEAR,'--next-month',NEXT,'--fixing',FIXING,
                        '--premium','2026-12-10','--payment','2026-12-31','--rate','.04'],check=True)
        facts=json.loads(audit.read_text())
        assert facts['leg_implied_spread_interval']==['-0.37','-0.33']
        assert facts['excluded_events_or_books']==dict(other_instrument=1,future_event=2,option_stale=1,
                                                       option_unusable=1,fresh_options=14,fresh_strikes=7)
        fit,rows=run(out,exe)
        assert fit['fit_status']=='ok'
        assert int(fit['train_strikes'])==3 and int(fit['test_contracts'])==8
        assert int(fit['mid_inside'])==8 and int(fit['all_training_vols_inside'])==8
        for row in rows:
            if row['fold']!='test':
                assert math.isnan(float(row['model_mid']))
                continue
            cp=1 if row['side']=='C' else -1
            k=float(row['strike'])
            for s,v in [('model_mid','train_vol'),('model_lo','train_vol_lo'),('model_hi','train_vol_hi')]:
                assert abs(float(row[s])-price(cp,float(fit['spread']),k,float(fit[v])))<1.e-13
        for k in {x['strike'] for x in rows}:
            assert len({x['fold'] for x in rows if x['strike']==k})==1
        counter=base/'counter.csv'
        data=out.read_text().splitlines(keepends=True)
        # Change only a held-out call, leave every training quote untouched.
        for j,line in enumerate(data):
            if line.startswith('C,-0.95,'):
                cp,k,bid,ask=line.strip().split(',')
                data[j]=f'{cp},{k},{Decimal(bid)+Decimal(".05")},{Decimal(ask)+Decimal(".05")}\n'
                break
        else: raise AssertionError('held-out call not found')
        counter.write_text(''.join(data))
        changed,rows2=run(counter,exe)
        assert changed['train_vol']==fit['train_vol'] and changed['train_vol_lo']==fit['train_vol_lo']
        assert int(changed['mid_inside'])==7 and int(changed['any_training_vol_inside'])==7
        miss=next(r for r in rows2 if r['strike']==rows[0]['strike'] and r['side']=='C')
        assert miss['coverage']=='2' and miss['envelope']=='3'
        assert 0.03<float(changed['max_miss'])<.04
        train_conflict,_=run(ROOT/'fixtures/brent_brm_conflict_synthetic.csv',exe)
        assert train_conflict['fit_status']=='outside_bounds' and math.isnan(float(train_conflict['max_miss']))
    return {'data':'synthetic only','train_strikes':int(fit['train_strikes']),
            'test_contracts':int(fit['test_contracts']),'base_within_quotes':int(fit['mid_inside']),
            'altered_within_quotes':int(changed['mid_inside']),
            'altered_max_miss':float(changed['max_miss']),'snapshot':facts}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe')
    p.add_argument('--output',type=Path,default=ROOT/'benchmarks/brm_strike_replay.json')
    a=p.parse_args()
    d=json.dumps(verify(str(Path(a.exe).resolve())),indent=2)+'\n'
    a.output.write_text(d)
    print(d,end='')
