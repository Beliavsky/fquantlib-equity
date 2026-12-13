"""Select a deterministic SPY replay panel from two public vendor samples.

The resulting row file is for local use. Do not redistribute vendor quotes.
"""
import argparse
import csv
import datetime as dt
import io
import zipfile
from pathlib import Path

# (valuation date, 1m Treasury percentage, next ex-date, previous cash amount).
# The two near-dividend amounts are prior-quarter proxies, not future actuals.
HIST = [
    ("2022-09-15", 2.76, "2022-09-16", 1.576871),
    ("2022-09-22", 2.73, None, 0.),
    ("2022-12-15", 3.95, "2022-12-16", 1.596398),
    ("2022-12-22", 3.80, None, 0.),
]
CB = ("2023-08-25", 5.56, None, 0.)
STRIKE_TARGETS = (.94, .96, .98, .99, 1., 1.01, 1.02, 1.04, 1.06)


def hist_quotes(rows, day):
    for r in rows:
        ex=dt.date.fromisoformat(r["expiration"])
        k=float(r["strike"])
        side=r["type"][:1].upper()
        if (r["underlying"]!="SPY" or r["quote_date"]!=day or r["style"]!="A"
                or r["settlement_time"]!="PM" or r["last_trade_date"]!=day
                or float(r["volume"] or 0)<=0 or side not in ("C","P")):
            continue
        if r["contract"]!=f"SPY{ex:%y%m%d}{side}{round(1000*k):08d}":
            continue
        if not r["bid"] or not r["ask"] or not r["underlying_close"]:
            continue
        yield side,r["expiration"],k,float(r["underlying_close"]),float(r["bid"]),float(r["ask"])


def cboe_quotes(rows, day):
    for r in rows:
        if r["underlying_symbol"]!="SPY" or r["root"]!="SPY" or r["quote_date"]!=day or r["delivery_code"]:
            continue
        if min(float(r["bid_size_1545"] or 0),float(r["ask_size_1545"] or 0))<=0:
            continue
        lo,hi=(float(r[f] or 0) for f in ("underlying_bid_1545","underlying_ask_1545"))
        if not 0<lo<=hi:
            continue
        yield r["option_type"],r["expiration"],float(r["strike"]),(lo+hi)/2,float(r["bid_1545"]),float(r["ask_1545"])


def select(quotes,day,targets):
    eligible=[]
    date=dt.date.fromisoformat(day)
    for side,expiry,k,s,bid,ask in quotes:
        dte=(dt.date.fromisoformat(expiry)-date).days
        if not 1<=dte<=14 or not .94<=k/s<=1.06 or not .05<=bid<ask:
            continue
        if ask-bid>.30*(bid+ask)/2:
            continue
        eligible.append((side,expiry,k,s,bid,ask,dte))
    expiries=sorted({(r[6],r[1]) for r in eligible
                     if any(c[0]=="P" and c[1]==r[1] for c in eligible)
                     and any(c[0]=="C" and c[1]==r[1] for c in eligible)})
    if len(expiries)<2:
        raise ValueError(f"insufficient eligible expiries for {day}")
    selected=[]
    chosen=set()
    for target in targets:
        dte,expiry=min((e for e in expiries if e[1] not in chosen),key=lambda e:(abs(e[0]-target),e[0]))
        chosen.add(expiry)
        for side in ("C","P"):
            subset=[r for r in eligible if r[0]==side and r[1]==expiry]
            picks=set()
            for ratio in STRIKE_TARGETS:
                r=min(subset,key=lambda r:(abs(r[2]/r[3]-ratio),r[2],r[4],r[5]))
                if r not in picks:
                    selected.append(r[:-1])
                    picks.add(r)
    return selected


def csv_reader(archive,member):
    return csv.DictReader(io.TextIOWrapper(archive.open(member),encoding="utf-8-sig",newline=""))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("historicaldata_zip",type=Path)
    p.add_argument("cboe_zip",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--realized-eves",action="store_true",
                   help="only dividend eves, with subsequently realized amounts (sensitivity)")
    args=p.parse_args()
    with args.output.open("w",newline="") as out, zipfile.ZipFile(args.historicaldata_zip) as h, zipfile.ZipFile(args.cboe_zip) as c:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(["source","valuation","expiry","side","spot","strike","bid","ask","rate","ex_date","cash"])
        for day,rate,ex,cash in HIST:
            if args.realized_eves:
                if ex is None:
                    continue
                cash={"2022-09-16":1.596398,"2022-12-16":1.781400}[ex]
            rows=csv_reader(h,f"day_by_date/{day}_options.csv")
            for side,expiry,k,s,bid,ask in select(hist_quotes(rows,day),day,(1,8)):
                w.writerow(["historicaldata",day,expiry,side,s,k,bid,ask,rate/100,ex or "-",cash])
        if args.realized_eves:
            return
        day,rate,_,_=CB
        rows=csv_reader(c,"UnderlyingOptionsEODCalcs_2023-08-25_no_cgi_subscription.csv")
        for side,expiry,k,s,bid,ask in select(cboe_quotes(rows,day),day,(3,7)):
            w.writerow(["cboe1545",day,expiry,side,s,k,bid,ask,rate/100,"-",0])


if __name__=="__main__":
    main()
