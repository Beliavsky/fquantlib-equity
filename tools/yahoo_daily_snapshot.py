"""Save one day's Yahoo option chains and index levels for the SPX/SPY/VIX/VXX complex.

Run once a day after the close (16:15 New York, when VIX options stop
trading; Yahoo is delayed about 15 minutes, so 16:45 or later):

  python tools/yahoo_daily_snapshot.py
  python tools/yahoo_daily_snapshot.py --outdir d:/data/yahoo_options --max-days 450

It writes OUTDIR/YYYYMMDD/ for the last session date (from ^SPX history):
  spx.csv, spy.csv, vix.csv, vxx.csv  every expiration out to --max-days
      (all columns yfinance returns: contractSymbol, lastTradeDate, strike,
      lastPrice, bid, ask, change, percentChange, volume, openInterest,
      impliedVolatility, inTheMoney, ..., plus option_type, expiration);
  levels.csv  last five daily bars (open, high, low, close, volume) of
      ^SPX, SPY, ^VIX9D, ^VIX, ^VIX3M, ^VIX6M, ^VIX1Y, ^VVIX, VXX, ^IRX;
  info.txt    download time (UTC), session date, rows per file, failures.

Chains taken on a weekday evening have live bids and asks; on a weekend
they are zero and only lastPrice/lastTradeDate are usable (see
docs/CALIBRATION_2026_12_18.md). The chains feed tools/yahoo_vix_joint_input.py,
yahoo_risvix_input.py and yahoo_terminal_fit_input.py, which read the
columns they need and ignore the rest. Yahoo has no VIX futures: those
scripts take put-call parity forwards from the VIX chain instead.

An existing day directory is not overwritten unless --force is given.
Data are Yahoo Finance's and subject to its terms.
"""
import argparse
import datetime as dt
import os
import sys
import time

import pandas as pd
import yfinance as yf

CHAINS = {"spx": "^SPX", "spy": "SPY", "vix": "^VIX", "vxx": "VXX"}
LEVELS = ["^SPX", "SPY", "^VIX9D", "^VIX", "^VIX3M", "^VIX6M", "^VIX1Y", "^VVIX", "VXX", "^IRX"]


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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default="c:/data/yahoo_options", help="parent of the YYYYMMDD directories")
    ap.add_argument("--max-days", type=int, default=450, help="latest expiration, in calendar days ahead")
    ap.add_argument("--symbols", default="spx,spy,vix,vxx", help="subset of spx,spy,vix,vxx")
    ap.add_argument("--pause", type=float, default=0.3, help="seconds between chain requests")
    ap.add_argument("--force", action="store_true", help="overwrite an existing day directory")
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
    if os.path.isdir(day) and os.listdir(day) and not a.force:
        sys.exit(f"{day} exists; use --force to overwrite")
    os.makedirs(day, exist_ok=True)
    levels.to_csv(os.path.join(day, "levels.csv"), index=False, lineterminator="\n")

    now = dt.datetime.now(dt.timezone.utc)
    failures = []
    info = [f"downloaded_utc {now:%Y-%m-%d %H:%M:%S}", f"session {session}", f"max_days {a.max_days}"]
    for name in a.symbols.split(","):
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
    with open(os.path.join(day, "info.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(info) + "\n")
    print(f"wrote {day}")
    if failures:
        print("\n".join(failures), file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
