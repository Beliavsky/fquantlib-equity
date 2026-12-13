#!/usr/bin/env python3
"""Build a BRM panel from an authorized, normalized top-of-book event export."""
import argparse
import csv
import json
import re
from collections import Counter
from datetime import date, datetime, timezone
from decimal import Decimal, DecimalException
from pathlib import Path

NS = 1_000_000_000
EPOCH = datetime(1970,1,1,tzinfo=timezone.utc)
TS = re.compile(r"(\d{4}-\d\d-\d\d)T(\d\d:\d\d:\d\d)(?:\.(\d{1,9}))?Z\Z")
MONTH = re.compile(r"[0-9]{4}-(?:0[1-9]|1[0-2])\Z")
HEADER = ("product", "delivery_month", "near_month", "next_month", "fixing",
          "side", "strike", "timestamp_utc", "sequence", "bid", "ask", "bid_size", "ask_size")


def timestamp(s):
    m = TS.fullmatch(s)
    if m is None:
        raise ValueError("timestamp must be ISO UTC with Z (up to 9 decimal places): "+s)
    base = datetime.fromisoformat(m[1]+'T'+m[2]+'+00:00')-EPOCH
    return (base.days*86400+base.seconds)*NS+int((m[3] or '').ljust(9,'0'))


def clean_date(s):
    if date.fromisoformat(s).isoformat() != s:
        raise ValueError("use YYYY-MM-DD: "+s)
    return s


def clean_month(s):
    if not MONTH.fullmatch(s) or int(s[:4])==0:
        raise ValueError("use YYYY-MM: "+s)
    return 12*int(s[:4])+int(s[5:])


def decimal(text, cap):
    x=Decimal(text)
    if not x.is_finite() or abs(x)>cap or (x!=0 and abs(x)<Decimal('1e-25')):
        raise ValueError("numeric field out of supported range")
    return x


def book(row, key):
    try:
        bid=decimal(row['bid'],Decimal('1e12'))
        ask=decimal(row['ask'],Decimal('1e12'))
        sizes=(decimal(row['bid_size'],Decimal('1e12')),decimal(row['ask_size'],Decimal('1e12')))
    except (DecimalException, ValueError):
        return None
    if min(sizes)<=0 or bid>ask or (key[0]=='BRM' and bid<0):
        return None
    return bid,ask,*sizes


def snapshot(events, asof, near, nxt, fixing, max_age):
    anchor=timestamp(asof)
    latest={}
    audit=Counter()
    for row in events:
        if None in row or any(x is None for x in row.values()):
            raise ValueError("wrong number of fields in event row")
        product=row['product']
        if product=='BRN' and row['delivery_month'] in (near,nxt):
            key=(product,row['delivery_month'])
        elif product=='BRM' and (row['near_month'],row['next_month'],row['fixing'])==(near,nxt,fixing):
            if row['side'] not in ('C','P'):
                raise ValueError('option side must be C/P')
            strike=decimal(row['strike'],Decimal('1e12'))
            key=(product,row['side'],strike)
        else:
            audit['other_instrument']+=1
            continue
        when=timestamp(row['timestamp_utc'])
        if when>anchor:
            audit['future_event']+=1
            continue
        seq=int(row['sequence'])
        if seq<0:
            raise ValueError('sequence must be nonnegative')
        sortkey=when,seq
        b=book(row,key)
        if key not in latest or sortkey>latest[key][0]:
            latest[key]=(sortkey,b)
        elif sortkey==latest[key][0] and b!=latest[key][1]:
            raise ValueError('conflicting books at same timestamp and sequence: '+repr(key))
    good={}
    age={}
    for key,((ts,_),b) in latest.items():
        delay=Decimal(anchor-ts)/NS
        typ='option' if key[0]=='BRM' else 'future'
        if delay>max_age:
            audit[typ+'_stale']+=1
            continue
        if b is None:
            audit[typ+'_unusable']+=1
            continue
        good[key]=b
        age[key]=delay
    missed=[month for month in (near,nxt) if ('BRN',month) not in good]
    if missed:
        raise ValueError('missing fresh two-sided BRN futures quotes for '+', '.join(missed))
    futures=[]
    for month in (near,nxt):
        b,a,*_=good['BRN',month]
        futures.append((b,a))
    options=[(key,ba) for key,ba in good.items() if key[0]=='BRM']
    if len(set(k[2] for k,_ in options))<2:
        raise ValueError('need fresh two-sided BRM books at two or more distinct strikes')
    options.sort(key=lambda r:(r[0][2],r[0][1]))
    if len(options)>4096:
        raise ValueError('too many active BRM contracts for the native runner')
    near_bid,near_ask=futures[0]
    next_bid,next_ask=futures[1]
    audit.update({'fresh_options':len(options),'fresh_strikes':len(set(k[2] for k,_ in options))})
    result={
        'as_of_utc':asof,'near_month':near,'next_month':nxt,'fixing':fixing,
        'max_age_seconds':str(max_age),'excluded_events_or_books':dict(audit),
        'leg_quote_age_seconds':{m:str(age['BRN',m]) for m in (near,nxt)},
        'oldest_option_quote_age_seconds':str(max(age[k] for k,_ in options)),
        'leg_implied_spread_interval':[str(near_bid-next_ask),str(near_ask-next_bid)],
    }
    return [(b+a)/2 for b,a in futures],options,result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('events',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--audit',type=Path,required=True)
    p.add_argument('--source',required=True,help='label for the authorized data source')
    for key in ('as-of','near-month','next-month','fixing','premium','payment','rate'):
        p.add_argument('--'+key,required=True)
    p.add_argument('--max-age-seconds',default='60',help='maximum age of each book as of snapshot')
    a=p.parse_args()
    paths=[a.events.resolve(),a.output.resolve(),a.audit.resolve()]
    if len(set(paths))!=3 or a.output.exists() or a.audit.exists():
        p.error('output and audit must be distinct new files')
    try:
        if not a.source.strip():
            raise ValueError('missing source name')
        if clean_month(a.next_month)!=clean_month(a.near_month)+1:
            raise ValueError('deliveries must be consecutive')
        for d in (a.as_of[:10],a.fixing,a.premium,a.payment):
            clean_date(d)
        if not a.as_of[:10]<a.fixing<a.near_month+'-01':
            raise ValueError('replay is date-based and requires as-of before the fixing day')
        if a.premium<a.as_of[:10] or a.payment<max(a.premium,a.fixing):
            raise ValueError('invalid payment dates')
        r=decimal(a.rate,Decimal(1))
        ma=decimal(a.max_age_seconds,Decimal(86400))
        if ma<0:
            raise ValueError('maximum age cannot be negative')
        with a.events.open(newline='',encoding='utf-8-sig') as ff:
            rows=csv.DictReader(ff)
            if rows.fieldnames is None or len(rows.fieldnames)!=len(set(rows.fieldnames)) or not set(HEADER)<=set(rows.fieldnames):
                raise ValueError('missing or duplicate event columns; expected '+','.join(HEADER))
            legs,quotes,audit=snapshot(rows,a.as_of,a.near_month,a.next_month,a.fixing,ma)
    except (OSError,DecimalException,ValueError) as exc:
        p.error(str(exc))
    with a.output.open('x',newline='',encoding='utf-8') as out:
        wr=csv.writer(out,lineterminator='\n')
        wr.writerow('asof,fixing,premium,payment,near_month,next_month,near_price,next_price,rate'.split(','))
        wr.writerow([a.as_of[:10],a.fixing,a.premium,a.payment,a.near_month,a.next_month,*legs,r])
        wr.writerow(['side','strike','bid','ask'])
        for (_,side,k),(bid,ask,*_) in quotes:
            wr.writerow([side,k,bid,ask])
    audit.update(source=a.source,premium=a.premium,payment=a.payment)
    with a.audit.open('x',encoding='utf-8') as handle:
        json.dump(audit,handle,indent=2)
        handle.write('\n')


if __name__=='__main__':
    main()
