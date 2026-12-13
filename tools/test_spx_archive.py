"""Check archive-replay denominators, date votes, and common tier support."""
from benchmark_spx_archive import choose_winner, compare, gap_groups, summarize


def row(gap,a,b):
    def pred(err,name):
        return ("fit_failed",None) if err is None else (name,(err,0.,0.))
    return gap,pred(a,"ok"),pred(b,"quadratic")


def main():
    panel = {25:[row(24,9,None),row(25,None,3),row(50,1,2),row(100,None,None)],
             31:[row(10,2,1),row(20,3,2),row(35,4,1),row(80,None,None)]}
    other = {25:[row(55,2,1)],31:[row(40,None,1)]}
    empty_day = {25:[row(80,1,None)],31:[row(75,None,None)]}
    report = summarize([panel,other,empty_day])
    a,b = (report["tiers"][t] for t in (25,31))
    assert a["coverage"] == dict(both=2,svi_only=2,quadratic_only=1,neither=1)
    assert b["coverage"] == dict(both=3,svi_only=0,quadratic_only=1,neither=2)
    assert a["date_wins"] == {"svi":1,"quadratic":1,"tie":0,"no_common_prices":1}
    assert b["date_wins"] == {"svi":0,"quadratic":1,"tie":0,"no_common_prices":2}
    assert a["svi"]["unpriced_reasons"] == {"fit_failed":2}
    assert a["quadratic"]["unpriced_reasons"] == {"fit_failed":3}
    same = report["common_both_tiers"]
    assert same[25]["svi"]["otm_rmse"] == 1 and same[25]["quadratic"]["otm_rmse"] == 2
    assert same[31]["svi"]["otm_rmse"] == 4 and same[31]["quadratic"]["otm_rmse"] == 1
    assert [g["held_out"] for g in gap_groups(panel[25]).values()] == [1,1,1,1]
    assert choose_winner(compare([row(10,2.,2.+1e-10)])) == "tie"
    assert summarize([])["tiers"][25]["held_out"] == 0
    print("SPXW archive summary: denominators, ties, date votes, gap cutoffs, and four-way common support passed.")


if __name__ == "__main__":
    main()
