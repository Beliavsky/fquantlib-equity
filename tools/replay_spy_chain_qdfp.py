"""Replay Cboe sample 217 with FD and QdFp; emit aggregates, not vendor rows."""
import argparse
from collections import Counter
import csv
from datetime import date
from hashlib import sha256
import io
import json
import math
from pathlib import Path
from statistics import median
import subprocess
import tempfile
from time import perf_counter
from zipfile import ZipFile

DAY = date(2023, 8, 25)
EXPIRIES = ('2023-09-01', '2023-09-08')
RATE = .053
DIGEST = '981be1aafe6970e798d5be42f049e6c5b6e507f01cb1509ab513e9bc2e08da24'
MEMBER = 'UnderlyingOptionsEODCalcs_2023-08-25_no_cgi_subscription.csv'
FIELDS = ('implied_vol', 'bid_iv', 'ask_iv')
STATUS = ('status', 'bid_status', 'ask_status')


def load(archive):
    if sha256(archive.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Not the pinned Cboe sample 217 archive')
    groups, spot = {}, set()
    with ZipFile(archive) as z, z.open(MEMBER) as f:
        for row in csv.DictReader(io.TextIOWrapper(f, encoding='utf-8-sig', newline='')):
            expiry = row['expiration']
            if (row['root'] != 'SPY' or row['underlying_symbol'] != 'SPY'
                    or row['quote_date'] != DAY.isoformat() or row['delivery_code']
                    or expiry not in EXPIRIES):
                continue
            bid, ask = (float(row[f'{s}_1545'] or 0) for s in ('bid', 'ask'))
            if not 0 < bid <= ask or min(float(row[f'{s}_size_1545'] or 0) for s in ('bid', 'ask')) <= 0:
                continue
            spot.add(tuple(float(row[f'underlying_{s}_1545']) for s in ('bid', 'ask')))
            strike, side = float(row['strike']), row['option_type']
            group = groups.setdefault((expiry, strike), {})
            if side in group:
                raise ValueError('Duplicate snapshot contract')
            group[side] = bid, ask
    if spot != {(440.78, 440.80)}:
        raise ValueError('Unexpected synchronized underlying quote')
    panel = {}
    for (expiry, strike), pair in sorted(groups.items()):
        if set(pair) != {'C', 'P'}:
            continue
        for side, (bid, ask) in sorted(pair.items()):
            panel[f'{expiry}_{strike:g}_{side}'] = (expiry, side, strike, bid, ask)
    if [sum(v[0] == e for v in panel.values()) for e in EXPIRIES] != [222, 214]:
        raise ValueError('Unexpected panel size')
    return panel


def run(exe, directory, panel, engine, spot, mesh=(320, 480), repeats=1):
    path = directory / 'quotes.csv'
    with path.open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('id,exercise,side,spot,strike,years,rate,dividend_yield,bid,ask,schedule'.split(','))
        for key, (expiry, side, strike, bid, ask) in panel.items():
            t = (date.fromisoformat(expiry) - DAY).days / 365
            w.writerow((key, 'A', side, spot, strike, t, RATE, 0, bid, ask, '-'))
    args = [str(exe), str(path), '-', *map(str, mesh), '--concentrated', '--bid-ask', f'--engine={engine}']
    times, output = [], None
    for _ in range(repeats):
        start = perf_counter()
        p = subprocess.run(args, check=True, capture_output=True, text=True, timeout=600)
        times.append(perf_counter() - start)
        if output is not None and p.stdout != output:
            raise RuntimeError(f'Non-deterministic {engine} output')
        output = p.stdout
    rows = {r['id']: r for r in csv.DictReader(io.StringIO(output))}
    if set(rows) != set(panel):
        raise RuntimeError(f'Incomplete {engine} result')
    if engine == 'qdfp' and {r['iv_engine'] for r in rows.values()} != {'qdfp'}:
        raise RuntimeError('Unexpected FD routing on clean SPY snapshot')
    return rows, times


def call(spot, strike, years, vol):
    discount = math.exp(-RATE * years)
    if vol == 0:
        return max(0., spot - strike * discount)
    s = vol * math.sqrt(years)
    d1 = math.log(spot / strike) / s + RATE * years / s + .5 * s
    cdf = lambda x: .5 * math.erfc(-x / math.sqrt(2.))
    return spot * cdf(d1) - strike * discount * cdf(d1 - s)


def exact_call_iv(spot, strike, t, price):
    lo, hi = 0., 8.
    if price <= call(spot, strike, t, lo) or price >= call(spot, strike, t, hi):
        return None
    for _ in range(65):
        mid = (lo + hi) / 2
        if call(spot, strike, t, mid) < price:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def spread(xs):
    return dict(n=len(xs), median=median(xs) if xs else None, max=max(xs) if xs else None)


def stats(keys, a, b, labels=("fd", "qdfp")):
    ans = dict(rows=len(keys))
    for field, pred, cols in (
        ('mid', 'status', FIELDS[:1]), ('band', 'iv_band_status', FIELDS[1:]),
    ):
        aa, bb = ({k for k in keys if m[k][pred] == 'ok'} for m in (a, b))
        common = aa & bb
        r = {f"{labels[0]}_ok": len(aa), f"{labels[1]}_ok": len(bb),
             f"{labels[0]}_only": len(aa-bb), f"{labels[1]}_only": len(bb-aa)}
        r.update(dict(common=len(common),
                 abs_difference_vol_points=spread([
                     100 * abs(float(a[k][c]) - float(b[k][c])) for k in common for c in cols])))
        if field == 'band':
            r['disjoint'] = sum(max(float(a[k]['bid_iv']), float(b[k]['bid_iv']))
                                > min(float(a[k]['ask_iv']), float(b[k]['ask_iv'])) for k in common)
            if labels[1] == 'qdfp':
                r['disjoint_qdfp_outer'] = sum(
                    max(float(a[k]['bid_iv']), float(b[k]['bid_iv_num_lo']))
                    > min(float(a[k]['ask_iv']), float(b[k]['ask_iv_num_hi'])) for k in common)
        ans[field] = r
    ans['statuses'] = {mode: {s: dict(Counter(rows[k][s] for k in keys))
                             for s in ('status', 'bid_status', 'ask_status', 'iv_band_status')}
                       for mode, rows in zip(labels, (a, b))}
    return ans


def call_control(panel, rows, spot):
    errors, dollars, exact, missed, false_ok = [], [], 0, 0, 0
    for k, (e, side, strike, bid, ask) in panel.items():
        if side != 'C':
            continue
        t = (date.fromisoformat(e) - DAY).days / 365
        for field, status, target in zip(FIELDS, STATUS, ((bid + ask) / 2, bid, ask)):
            ref = exact_call_iv(spot, strike, t, target)
            ok = rows[k][status] == 'ok'
            if ref is not None:
                exact += 1
                missed += not ok
            if ok:
                vol = float(rows[k][field])
                dollars.append(abs(call(spot, strike, t, vol) - target))
                if ref is not None:
                    errors.append(100 * abs(vol - ref))
                else:
                    false_ok += 1
    return dict(invertible_targets=exact, not_reliably_reported=missed, ok_outside_exact_bounds=false_ok,
                abs_iv_error_vol_points=spread(errors), abs_reprice_error_dollars=spread(dollars))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('sample_zip', type=Path)
    ap.add_argument('executable', type=Path)
    ap.add_argument('--repeats', type=int, default=3)
    args = ap.parse_args()
    if args.repeats < 1:
        ap.error('repeats must be positive')
    exe, panel = args.executable.resolve(), load(args.sample_zip)
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        spot = 440.79
        fd, fdt = run(exe, work, panel, 'fd', spot, repeats=args.repeats)
        qd, qdt = run(exe, work, panel, 'qdfp', spot, repeats=args.repeats)
        comparison = {'all': stats(panel, fd, qd)}
        for e in EXPIRIES:
            for side in ('C', 'P'):
                comparison[e + ':' + side] = stats([k for k, r in panel.items() if r[:2] == (e, side)], fd, qd)
        control = {'fd': call_control(panel, fd, spot), 'qdfp': call_control(panel, qd, spot)}

        # Refine all put success/coverage disagreements and the worst common
        # midpoint errors. Calls instead have an exact, independent control.
        puts = [k for k, r in panel.items() if r[1] == 'P']
        def disjoint(k):
            a, b = fd[k], qd[k]
            return a['iv_band_status'] == b['iv_band_status'] == 'ok' and (
                max(float(a['bid_iv']), float(b['bid_iv'])) > min(float(a['ask_iv']), float(b['ask_iv'])))
        marked = {k for k in puts if
                  any((fd[k][s] == 'ok') != (qd[k][s] == 'ok') for s in (*STATUS, 'iv_band_status'))
                  or disjoint(k)}
        common = [k for k in puts if fd[k]['status'] == qd[k]['status'] == 'ok']
        marked.update(sorted(common, key=lambda k: abs(float(fd[k]['implied_vol'])
                                                         - float(qd[k]['implied_vol'])), reverse=True)[:5])
        refined_panel = {k: panel[k] for k in sorted(marked)}
        fine, _ = run(exe, work, refined_panel, 'fd', spot, mesh=(640, 960))
        refined = dict(vs_base_fd=stats(marked, fine, fd, ('fine_fd', 'base_fd')),
                       vs_qdfp=stats(marked, fine, qd, ('fine_fd', 'qdfp')),
                       disjoint_base_still_disjoint=sum(disjoint(k)
                           and fine[k]['iv_band_status'] == 'ok'
                           and max(float(fine[k]['bid_iv']), float(qd[k]['bid_iv']))
                           > min(float(fine[k]['ask_iv']), float(qd[k]['ask_iv'])) for k in marked))

        spot_tests = {}
        for shifted in (440.78, 440.80):
            shifted_rows, _ = run(exe, work, panel, 'qdfp', shifted)
            spot_tests[str(shifted)] = stats(panel, qd, shifted_rows, ('mid_spot', 'shifted_spot'))
        print(json.dumps(dict(snapshot='2023-08-25 15:45 America/New_York', spot=spot,
                              rate=RATE, cash_events=0, fd_mesh=[320, 480],
                              times_seconds=dict(fd=fdt, qdfp=qdt), speed_ratio=median(fdt)/median(qdt),
                              comparisons=comparison, exact_call_control=control,
                              refined_puts=refined, spot_input_sensitivity=spot_tests), indent=2))


if __name__ == '__main__':
    main()
