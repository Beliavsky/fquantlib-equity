"""Save one day's option chains, index levels and ES/VIX futures for the SPX/SPY/VIX/VXX complex.

Run once a day after the close (16:15 New York, when VIX options stop
trading; Yahoo is delayed about 15 minutes, so 16:45 or later):

  python tools/yahoo_daily_snapshot.py
  python tools/yahoo_daily_snapshot.py --outdir d:/data/yahoo_options --max-days 450
  python tools/yahoo_daily_snapshot.py --futures-only   (refresh the futures later)

It writes OUTDIR/YYYYMMDD/ for the last session date (from ^SPX history):
  spx.csv, spy.csv, vix.csv, vxx.csv  every expiration out to --max-days
      (all columns yfinance returns: contractSymbol, lastTradeDate, strike,
      lastPrice, bid, ask, change, percentChange, volume, openInterest,
      impliedVolatility, inTheMoney, ..., plus option_type, expiration);
  levels.csv  last five daily bars (open, high, low, close, volume) of
      ^SPX, SPY, ^VIX9D, ^VIX, ^VIX3M, ^VIX6M, ^VIX1Y, ^VVIX, VXX, ^IRX;
  es_futures.csv  last five daily bars of each quarterly E-mini S&P 500
      contract (Yahoo ESH27.CME etc.) expiring within --futures-days, and
      of the continuous front contract ES=F, with symbol, contract month
      and expiration (third Friday) columns;
  vx_futures.csv  last five rows of each Cboe VIX futures contract (VX,
      monthly and weekly) expiring within --futures-days, all Cboe columns
      (Trade Date, Futures, Open, High, Low, Close, Settle, Change, Total
      Volume, EFP, Open Interest) plus expiration. Settle is the daily
      settlement price; Close is 0 on days without a trade;
  info.txt    download time (UTC), session date, rows per file, failures.

Chains taken on a weekday evening have live bids and asks; on a weekend
they are zero and only lastPrice/lastTradeDate are usable (see
docs/CALIBRATION_2026_12_18.md). The chains feed tools/yahoo_vix_joint_input.py,
yahoo_risvix_input.py and yahoo_terminal_fit_input.py, which read the
columns they need and ignore the rest. Yahoo has no VIX futures, so they
come from Cboe's per-contract history files
(cdn.cboe.com/data/us/futures/market_statistics/historical_data/VX/VX_<expiration>.csv).
Those files are named by expiration and not listed anywhere, so every
Tuesday and Wednesday in the window is tried (expirations are Wednesdays,
or the Tuesday before when the Wednesday is a holiday); Cboe answers 403
for dates without a contract. Cboe posts the day's settlement in the
evening; if vx_futures.csv lacks the session date, rerun later with
--force or --futures-only. The futures code is adapted from
c:/python/code/xget_futures_prices.py and xget_vix_futures.py.

An existing day directory is not overwritten unless --force is given.
Data are Yahoo Finance's and subject to its terms.
"""
import argparse
import datetime as dt
import io
import os
import sys
import time
from zoneinfo import ZoneInfo

import pandas as pd
import requests
import yfinance as yf

CHAINS = {"spx": "^SPX", "spy": "SPY", "vix": "^VIX", "vxx": "VXX"}
LEVELS = ["^SPX", "SPY", "^VIX9D", "^VIX", "^VIX3M", "^VIX6M", "^VIX1Y", "^VVIX", "VXX", "^IRX"]
MONTH_CODES = "FGHJKMNQUVXZ"
CBOE_VX = "https://cdn.cboe.com/data/us/futures/market_statistics/historical_data/VX"
BARS = 5  # daily rows kept per futures contract


def retry(f, tries=4, wait=5.0):
    """Call f(), retrying with a growing wait; re-raise the last error."""
    for k in range(tries):
        try:
            return f()
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(wait * (k + 1))


def chain(symbol, max_days, today, failures, pause):
    """All calls and puts of symbol expiring within max_days of today."""
    tkr = yf.Ticker(symbol)
    exps = retry(lambda: list(tkr.options))
    keep = [e for e in exps if (dt.date.fromisoformat(e) - today).days <= max_days]
    frames = []
    for e in keep:
        try:
            c = retry(lambda: tkr.option_chain(e))
        except Exception as err:
            failures.append(f"{symbol} {e}: {err}")
            continue
        frames.append(c.calls.assign(option_type="call", expiration=e))
        frames.append(c.puts.assign(option_type="put", expiration=e))
        time.sleep(pause)
    if not frames:
        return pd.DataFrame(), 0
    return pd.concat(frames, ignore_index=True), len(keep)


def third_friday(year, month):
    d = dt.date(year, month, 15)
    return d + dt.timedelta(days=(4 - d.weekday()) % 7)


def es_futures(today, max_days, failures):
    """Last BARS daily bars of ES=F and of each quarterly ES contract whose
    third-Friday expiration is from today to today + max_days."""
    contracts = [("ES=F", "", None)]
    y, m = today.year, today.month
    while True:
        if m in (3, 6, 9, 12):
            exp = third_friday(y, m)
            if exp > today + dt.timedelta(days=max_days):
                break
            if exp >= today:
                contracts.append((f"ES{MONTH_CODES[m - 1]}{y % 100:02d}.CME", f"{y}-{m:02d}", exp))
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)
    frames = []
    for sym, month, exp in contracts:
        try:
            h = retry(lambda: yf.Ticker(sym).history(period="1mo", auto_adjust=False))
        except Exception as err:
            failures.append(f"{sym}: {err}")
            continue
        if h.empty:
            failures.append(f"{sym}: no data")
            continue
        h = h[["Open", "High", "Low", "Close", "Volume"]].tail(BARS).copy()
        h.index = h.index.date
        h.index.name = "date"
        frames.append(h.assign(symbol=sym, contract_month=month, expiration=exp).reset_index())
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def vx_futures(today, max_days, failures, pause):
    """Last BARS rows of each Cboe VX contract expiring from today to
    today + max_days, found by trying every Tuesday and Wednesday."""
    frames = []
    with requests.Session() as http:
        d = today
        while d <= today + dt.timedelta(days=max_days):
            if d.weekday() in (1, 2):
                url = f"{CBOE_VX}/VX_{d.isoformat()}.csv"
                try:
                    r = retry(lambda: http.get(url, timeout=20), tries=3, wait=2.0)
                except Exception as err:
                    failures.append(f"VX {d}: {err}")
                    r = None
                if r is not None and r.status_code == 200 and r.content:
                    df = pd.read_csv(io.StringIO(r.text))
                    frames.append(df.tail(BARS).assign(expiration=d.isoformat()))
                    time.sleep(pause)
                elif r is not None and r.status_code not in (403, 404):
                    failures.append(f"VX {d}: HTTP {r.status_code}")
            d += dt.timedelta(days=1)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def futures_line(name, df, date_col, session):
    """Summary line: contracts, rows, contracts with a row on session."""
    if df.empty:
        return f"{name}: no contracts"
    key = "symbol" if "symbol" in df else "expiration"
    dates = pd.to_datetime(df[date_col]).dt.date
    on = df[dates == session][key].nunique()
    return f"{name}: {df[key].nunique()} contracts, {len(df)} rows, {on} with a row on {session}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="c:/data/yahoo_options", help="parent of the YYYYMMDD directories")
    ap.add_argument("--max-days", type=int, default=450, help="latest expiration, in calendar days ahead")
    ap.add_argument("--symbols", default="spx,spy,vix,vxx", help="subset of spx,spy,vix,vxx")
    ap.add_argument("--pause", type=float, default=0.3, help="seconds between chain requests")
    ap.add_argument("--force", action="store_true", help="overwrite an existing day directory")
    ap.add_argument("--futures-days", type=int, default=400,
                    help="latest futures expiration, in calendar days ahead")
    ap.add_argument("--no-futures", action="store_true", help="skip ES and VX futures")
    ap.add_argument("--futures-only", action="store_true",
                    help="only (re)write es_futures.csv and vx_futures.csv in the session directory")
    a = ap.parse_args()

    levels = []
    for s in LEVELS:
        try:
            h = retry(lambda: yf.Ticker(s).history(period="5d", auto_adjust=False))
        except Exception as err:
            print(f"levels {s}: {err}", file=sys.stderr)
            continue
        if h.empty:
            continue
        h = h[["Open", "High", "Low", "Close", "Volume"]].copy()
        h.index = h.index.date
        h.index.name = "date"
        levels.append(h.assign(symbol=s).reset_index())
    if not levels:
        sys.exit("no index levels: Yahoo unreachable?")
    levels = pd.concat(levels, ignore_index=True)
    spx = levels[levels.symbol == "^SPX"]
    session = max(spx.date) if len(spx) else max(levels.date)

    day = os.path.join(a.outdir, session.strftime("%Y%m%d"))
    if os.path.isdir(day) and os.listdir(day) and not (a.force or a.futures_only):
        sys.exit(f"{day} exists; use --force to overwrite or --futures-only to refresh the futures")
    os.makedirs(day, exist_ok=True)
    now = dt.datetime.now(dt.timezone.utc)
    failures = []
    info = [f"downloaded_utc {now:%Y-%m-%d %H:%M:%S}", f"session {session}", f"max_days {a.max_days}"]
    if not a.futures_only:
        levels.to_csv(os.path.join(day, "levels.csv"), index=False, lineterminator="\n")
    if not a.no_futures:
        info.append(f"futures_days {a.futures_days}")
        today = now.astimezone(ZoneInfo("America/New_York")).date()
        t0 = time.time()
        es = es_futures(today, a.futures_days, failures)
        es.to_csv(os.path.join(day, "es_futures.csv"), index=False, lineterminator="\n")
        line = futures_line("es_futures", es, "date", session) + f", {time.time() - t0:.0f}s"
        print(line)
        info.append(line)
        t0 = time.time()
        vx = vx_futures(today, a.futures_days, failures, a.pause)
        vx.to_csv(os.path.join(day, "vx_futures.csv"), index=False, lineterminator="\n")
        line = futures_line("vx_futures", vx, "Trade Date", session) + f", {time.time() - t0:.0f}s"
        print(line)
        info.append(line)
    for name in ([] if a.futures_only else a.symbols.split(",")):
        sym = CHAINS[name]
        t0 = time.time()
        try:
            df, nexp = chain(sym, a.max_days, now.date(), failures, a.pause)
        except Exception as err:
            failures.append(f"{sym}: {err}")
            continue
        df.to_csv(os.path.join(day, f"{name}.csv"), index=False, lineterminator="\n")
        traded = 0
        if len(df):
            ltd = pd.to_datetime(df["lastTradeDate"], utc=True).dt.tz_convert("America/New_York").dt.date
            traded = int((ltd == session).sum())
        quoted = int((df.get("bid", pd.Series(dtype=float)) > 0).sum()) if len(df) else 0
        line = f"{name} {sym}: {nexp} expirations, {len(df)} rows, {traded} traded on {session}, {quoted} with bid > 0, {time.time() - t0:.0f}s"
        print(line)
        info.append(line)
    info += [f"failed {f}" for f in failures]
    info_name = "info_futures.txt" if a.futures_only else "info.txt"
    with open(os.path.join(day, info_name), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(info) + "\n")
    print(f"wrote {day}")
    if failures:
        print("\n".join(failures), file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
