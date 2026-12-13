"""Check fitted-smile PDE domain sensitivity on the original Cboe sample 217 ZIP."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_cboe_density import DAY, RATES, SHA256, read_cboe_pool
from benchmark_spx_density import add_strikes
from benchmark_spx_heston import cli_args, training_payload, write_csv
from benchmark_spx_holdout import PAIR_HEADER, discount_from_curve, run, select_panel, split_panel


def replay(archive, parity_exe, wing_exe, snapshot, dense_table=False):
    if sha256(archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError("unexpected Cboe sample ZIP checksum")
    with ZipFile(archive) as z:
        spot, pool = read_cboe_pool(z, snapshot)
    train, held = split_panel(select_panel(pool, DAY), 4)
    train = add_strikes(train, held, pool, 25)
    df = {p.expiry: discount_from_curve(DAY, p.expiry, RATES) for p in train}
    if len(df) != 6 or len(held) != 36:
        raise ValueError("unexpected panel size")
    if {(p.expiry, p.strike) for p in train} & {(p.expiry, p.strike) for p in held}:
        raise ValueError("holdout leaked into training")
    with tempfile.TemporaryDirectory() as d:
        quotes, rates = Path(d)/"train.csv", Path(d)/"rates.csv"
        write_csv(quotes, PAIR_HEADER, (p.csv_row() for p in train))
        write_csv(rates, ("date", "discount"), sorted(df.items()))
        repair = run(parity_exe, quotes, rates, cli_args(DAY, spot), "--repair")
    payload, indices, error = training_payload(DAY, spot, df, repair, held)
    if error:
        raise ValueError(error)
    command = [str(wing_exe)] + (['--dense-table'] if dense_table else [])
    proc = subprocess.run(command, text=True, input=payload, capture_output=True, timeout=300)
    if proc.returncode:
        raise RuntimeError(proc.stderr + proc.stdout)
    fit_line, audit_line, *lines = proc.stdout.splitlines()
    fit = float(fit_line.split(",")[1])
    nk, wing, g, wt, klim = audit_line.split(",")[1:]
    stats = dict(fit_rms=fit, sampled_nodes=int(nk), wing_nodes=int(wing),
                 min_density=float(g), min_calendar_derivative=float(wt), log_domain=float(klim))
    columns = ["analytic", "narrow", "middle", "wide", "wide_refined"]
    diffs = {col: [] for col in columns[1:]}
    misses = {col: 0 for col in columns}
    max_spread_distance = {col: 0.0 for col in columns}
    widths, nseen, wide_shift, width_shift = {}, set(), [], []
    classification_changes = {col: 0 for col in columns[1:]}
    for row in csv.DictReader(lines):
        key = int(row["slice"]), int(row["query"])
        if key in nseen:
            raise ValueError("repeated holdout")
        nseen.add(key)
        q = held[indices[key]]
        bid, ask = (q.pb, q.pa) if int(row["side"]) < 0 else (q.cb, q.ca)
        prices = {col: float(row[col]) for col in columns}
        for col, p in prices.items():
            distance = max(0, bid-p, p-ask)
            misses[col] += distance > 1e-8
            max_spread_distance[col] = max(max_spread_distance[col], distance)
            if col != "analytic":
                diffs[col].append(abs(p-prices["analytic"]))
                classification_changes[col] += (bid <= p <= ask) != (bid <= prices["analytic"] <= ask)
        width = float(row["wide_log_extent"])
        widths[q.expiry] = max(width, widths.get(q.expiry, 0))
        wide_shift.append(abs(prices["wide"]-prices["wide_refined"]))
        width_shift.append(abs(prices["narrow"]-prices["wide"]))
    if nseen != set(indices):
        raise ValueError("missing held-out prices")
    return dict(source=f"Cboe DataShop sample 217; SPXW {DAY} {snapshot} ET", training_rows=len(train),
                held_out=len(held), **stats, max_abs_pde_vs_analytic={k: max(v) for k,v in diffs.items()},
                spread_misses=misses, max_spread_distance=max_spread_distance,
                spread_classification_changes=classification_changes, max_narrow_to_wide_shift=max(width_shift),
                max_wide_refinement_shift=max(wide_shift), wide_log_extent=widths)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--parity-exe", required=True, type=Path)
    parser.add_argument("--wing-exe", required=True, type=Path)
    parser.add_argument("--snapshot", choices=["1545", "eod"], default="1545")
    parser.add_argument("--dense-table", action="store_true")
    args = parser.parse_args()
    print(json.dumps(replay(args.archive, args.parity_exe.resolve(strict=True),
                           args.wing_exe.resolve(strict=True), args.snapshot, args.dense_table), indent=2))
