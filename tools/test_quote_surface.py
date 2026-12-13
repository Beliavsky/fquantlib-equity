"""Check the European paired-quote-to-surface workflow end to end."""
import csv
from datetime import date
from pathlib import Path
import tempfile

from test_european_parity_chain import ARGS, FIX, invoke


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def group(rows, kind):
    return [r for r in rows if r["kind"] == kind]


def years(text):
    return (date.fromisoformat(text)-date(2024, 2, 28)).days/365


def linear(x, pairs):
    for (left, first), (right, last) in zip(pairs, pairs[1:]):
        if left-1e-13 <= x <= right+1e-13:
            return first+(x-left)/(right-left)*(last-first)
    raise AssertionError((x, pairs))


def main():
    name = "european_parity_chain"
    quotes = FIX/"example_surface_quotes.csv"
    rates = FIX/"example_surface_rates.csv"
    grid = f"--grid={FIX/'example_surface_grid.csv'}"
    results, _ = invoke(name, quotes, rates, *ARGS, "--surface", grid)
    refs = read(FIX/"quote_surface_quantlib_1_41.csv")
    nodes = group(results,"quote")
    assert len(nodes) == len(refs) == 15
    knot_error = 0
    for q, ref in zip(nodes, refs):
        assert q["date"] == ref["expiry"] and q["status"] == "used"
        x = float(ref["x"])
        assert abs(float(q["log_moneyness"])-x) < 1e-14
        assert q["side"] == ("P" if x < 0 else "C")
        assert abs(float(q["forward"])-float(ref["forward"])) < 3e-13
        vol = float(ref["vol"])
        assert q["bid_status"] == q["mid_status"] == q["ask_status"] == "ok", q
        assert float(q["bid_iv"]) < vol < float(q["ask_iv"])
        knot_error = max(knot_error,abs(float(q["mid_iv"])-vol))
    assert knot_error < 2e-14
    for row in group(results,"expiry"):
        assert row["status"] == "ok" and row["used"] == "5" and row["dropped"] == "0"
        assert row["spread_violations"] == row["butterfly_violations"] == "0", row
    summary, = group(results,"surface")
    assert summary["calendar_violations"] == summary["calendar_uncovered_pairs"] == "0"
    assert summary["calendar_tested_pairs"] == "2" and summary["status"] == "ok"

    queries = group(results,"grid")
    assert [r["status"] for r in queries] == ["ok"]*4+["outside_grid"]*3
    for row in queries[:4]:
        x = float(row["log_moneyness"])
        times = sorted({years(r["expiry"]) for r in refs})
        wt = [(t,linear(x,[(float(r["x"]),t*float(r["vol"])**2) for r in refs if years(r["expiry"]) == t]))
              for t in times]
        w = linear(years(row["date"]),wt)
        assert abs(float(row["total_variance"])-w) < 2e-14, row

    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder)/"perturbed.csv"
        data = read(quotes)
        # Equal call and put adjustments preserve parity but can break option bounds.
        for key in ("call_bid","call_ask","put_bid","put_ask"):
            data[1][key] = float(data[1][key])+120
        write(target,data)
        result, _ = invoke(name,target,rates,*ARGS,"--surface",grid)
        dropped = group(result,"quote")[1]
        assert dropped["status"] == "dropped" and dropped["mid_status"] == "outside_bounds" and not dropped["mid_iv"]
        first = group(result,"expiry")[0]
        assert first["status"] == "partial_smile" and first["used"] == "4" and first["dropped"] == "1"
        assert group(result,"surface")[0]["status"] == "ok"
        data = read(quotes)
        for q in data[:4]:
            for key in ("call_bid","call_ask","put_bid","put_ask"):
                q[key] = float(q[key])+120
        write(target,data)
        result, _ = invoke(name,target,rates,*ARGS,"--surface")
        assert group(result,"expiry")[0]["status"] == "bad_quotes"
        assert group(result,"quote")[4]["status"] == "eligible_no_smile"
        assert group(result,"surface")[0]["status"] == "incomplete_surface"
        # A zero OTM bid is a valid boundary IV, not an invented positive IV.
        data = read(quotes)
        data[0]["call_bid"] = float(data[0]["call_bid"])-float(data[0]["put_bid"])
        data[0]["put_bid"] = 0
        write(target,data)
        result, _ = invoke(name,target,rates,*ARGS,"--surface")
        leg = group(result,"quote")[0]
        assert leg["bid_status"] == "at_lower_bound" and float(leg["bid_iv"]) == 0, leg
        assert leg["mid_status"] == "ok" and leg["status"] == "used"
        # Move just one call price: now parity is inconsistent; do not bridge this date.
        data = read(quotes)
        for key in ("call_bid","call_ask"):
            data[6][key] = float(data[6][key])+10
        write(target,data)
        result, _ = invoke(name,target,rates,*ARGS,"--surface",grid)
        assert group(result,"expiry")[1]["status"] == "no_parity_overlap"
        assert all(q["status"] == "not_inverted" for q in group(result,"quote")[5:10])
        assert group(result,"surface")[0]["status"] == "incomplete_surface"
        assert all(q["status"] == "incomplete_surface" for q in group(result,"grid"))
        # Raise a single near-ATM knot, keeping parity, to break butterfly convexity
        # and make the middle expiry variance exceed the last expiry locally.
        data = read(quotes)
        for key in ("call_bid","call_ask","put_bid","put_ask"):
            data[7][key] = float(data[7][key])+10
        write(target,data)
        result, _ = invoke(name,target,rates,*ARGS,"--surface")
        assert int(group(result,"expiry")[1]["butterfly_violations"]) > 0
        assert int(group(result,"surface")[0]["calendar_violations"]) > 0
    invoke(name,quotes,rates,*ARGS,grid,fatal="--grid requires --surface")
    invoke(name,quotes,rates,*ARGS,"--surface","--factors",fatal="separate output modes")
    print(f"Quote surface: 15 OTM knots (max IV error {knot_error:.3g}), independent variance interpolation and defects passed.")


if __name__ == "__main__":
    main()
