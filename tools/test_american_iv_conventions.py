"""Check the dated chain's convention flags on identical synthetic quotes."""
import csv
import subprocess
import sys
from math import isclose

ARGS=[
    "fixtures/example_iv_conventions_chain.csv",
    "fixtures/example_iv_conventions_cash.csv",
    "512","768","--valuation-date=2026-07-02","--bid-ask","--concentrated",
]
DAILY=["--daily-exercise","--closed-dates=fixtures/example_iv_conventions_closures.csv"]
CLOCK=["--closed-variance-weight=.25"]


def invoke(extra):
    cmd=["fpm","run","american_chain",*sys.argv[1:],"--",*ARGS,*extra]
    lines=subprocess.check_output(cmd,text=True).splitlines()
    start=next(i for i,line in enumerate(lines) if line.startswith("line,id,"))
    return {r["id"]:r for r in csv.DictReader(lines[start:])}


def check_case(row,status,bid_status,ask_status):
    assert (row["iv_band_status"],row["bid_status"],row["ask_status"])==(status,bid_status,ask_status),row
    assert bool(row["iv_band_width"])==(status=="ok"),row


def main():
    base=invoke([])
    daily=invoke(DAILY)
    slow=invoke(DAILY+CLOCK)
    normalized=invoke(DAILY+CLOCK+["--keep-total-variance","--refine"])
    today=invoke(DAILY+["--include-valuation-exercise"])

    assert len(base)==len(daily)==len(slow)==len(normalized)==len(today)==7
    check_case(base["deep_put"],"both_ivs_unavailable","outside_bounds","flat_at_zero_vol_price")
    check_case(daily["deep_put"],"ok","ok","ok")
    check_case(today["flat_put"],"both_ivs_unavailable","flat_at_zero_vol_price","flat_at_zero_vol_price")
    for run in (daily,slow,normalized):
        check_case(run["below_daily_floor"],"one_iv_available","below_zero_vol_price","ok")
        check_case(run["cap_put"],"one_iv_available","ok","unbracketed_volatility")
    assert daily["european_put"]==base["european_put"]
    for key in ("bid_iv","ask_iv"):
        assert float(daily["pre_div_call"][key])>float(base["pre_div_call"][key])+.15
        assert float(slow["near_put"][key])>float(daily["near_put"][key])+.05
        assert isclose(float(normalized["european_put"][key]),float(base["european_put"][key]),abs_tol=5e-5)
    assert normalized["near_put"]["grid_status"]=="compared"
    assert abs(float(normalized["near_put"]["grid_iv_shift"]))<.001
    # Do not quietly activate calendars in year-fraction row mode.
    bad=subprocess.run(["fpm","run","american_chain",*sys.argv[1:],"--",ARGS[0],ARGS[1],"--daily-exercise"],
                       capture_output=True,text=True)
    assert bad.returncode!=0 and "require a valuation date" in bad.stderr
    print("Dated IV flags: 5 comparisons passed, including daily floor, missing endpoint, expiry-variance control and refinement.")


if __name__=="__main__":
    main()
