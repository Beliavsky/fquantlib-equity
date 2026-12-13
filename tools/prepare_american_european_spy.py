"""Prepare one SPY American chain from the locally downloaded public sample."""
import argparse
import collections
import datetime as dt
import math
from pathlib import Path
from zipfile import ZipFile

from prepare_spy_iv_panel import csv_reader, hist_quotes


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('sample_zip',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('--space',type=int,default=320)
    cli.add_argument('--time',type=int,default=480)
    a=cli.parse_args()
    trade='2022-09-15'
    expiry='2022-09-23'
    days=(dt.date.fromisoformat(expiry)-dt.date.fromisoformat(trade)).days
    t=days/365
    r=.0276  # Treasury one-month observation, flat financing proxy.
    cash=1.576871  # Previous distribution, not future realized amount.
    cash_t=(1-(16-9.5)/24)/365
    grouped=collections.defaultdict(dict)
    spots=set()
    with ZipFile(a.sample_zip) as z:
        for side,ex,k,s,bid,ask in hist_quotes(csv_reader(z,f'day_by_date/{trade}_options.csv'),trade):
            if ex!=expiry or not .94<=k/s<=1.06 or not .05<=bid<ask:
                continue
            if ask-bid>.30*(bid+ask)/2:
                continue
            if side in grouped[k]:
                raise ValueError(f'duplicate {side} at {k}')
            grouped[k][side]=(bid,ask)
            spots.add(s)
    if len(spots)!=1 or not grouped:
        raise ValueError('need one underlying spot and eligible quotes')
    s,=spots
    f=(s-cash*math.exp(-r*cash_t))*math.exp(r*t)
    with a.output.open('w') as out:
        print(s,t,r,0,f,a.space,a.time,1,len(grouped),file=out)
        print(cash_t,cash,file=out)
        for k,quotes in sorted(grouped.items()):
            print(k,*quotes.get('C',(-1,-1)),*quotes.get('P',(-1,-1)),file=out)


if __name__=='__main__':
    main()
