"""CLI uses the BAW core explicitly, with no silent fallback."""
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory

from test_european_parity_chain import FIX, invoke


def main():
    app = "american_bjerksund"
    demo = FIX/"example_american_baw.csv"
    rows,_ = invoke(app,demo)
    assert [r["branch"] for r in rows] == ["continuation","continuation","european_limit","exercise"],rows
    assert rows[-1]["price"] and isclose(float(rows[-1]["price"]),48.)
    assert not rows[2]["trigger_spot"] and rows[0]["trigger_spot"]
    with TemporaryDirectory() as tmp:
        f = Path(tmp)/"options.csv"
        f.write_text(demo.read_text().splitlines()[0]+"\n"+
                     "neg,P,100,100,1,-.01,.02,.2\n"
                     "short,P,100,100,1,.01,.02,1e-9\n"
                     "det,P,55,100,4,.05,.10,0\n"
                     "bad,X,100,100,1,.02,0,.2\n")
        out,_ = invoke(app,f)
        assert [r["status"] for r in out] == ["negative_rate_unsupported","variance_too_small","ok","invalid"],out
        assert all(not out[i]["price"] for i in (0,1,3))
        assert abs(float(out[2]["price"])-45.45454545454545)<1e-10
        assert out[2]["branch"] == "deterministic_exact"
        f.write_text("id,side,spot,strike,years,rate,dividend_yield,vol,cash\n")
        invoke(app,f,fatal="Expected CSV header")
    print("American Bjerksund CLI: opt-in prices, branches, negative rate, degenerate limits, and no cash inputs passed.")


if __name__ == "__main__":
    main()
