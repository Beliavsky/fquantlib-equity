"""Independent CIR-Laplace oracle and eligibility tests for the Heston/HW CSV route."""
import csv
import datetime as dt
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def rate_variance(t, a, eta):
    return (eta/a)**2 * (t + 2*math.expm1(-a*t)/a - math.expm1(-2*a*t)/(2*a))


def cir_price(t, s0, strike, vol, df, dq, a, eta, put=False):
    """Lewis inversion conditional on integrated CIR variance (rho_sv = 0)."""
    fwd = s0*dq/df
    w = rate_variance(t, a, eta)
    k, theta, xi = 1.15, 0.048, 0.49
    step = math.pi/(2*16384)
    integral = 0.0
    for j in range(16384):
        x = 0.5*math.tan(step*(j+0.5))
        z = 0.5*(x*x+0.25)
        g = math.sqrt(k*k+2*xi*xi*z)
        d = k+g+(g-k)*math.exp(-g*t)
        c = -2*z*math.expm1(-g*t)/d
        log_a = 2*k*theta/xi**2*(math.log(2*g/d)+(k-g)*t/2)
        integral += 2*math.cos(x*math.log(fwd/strike))*math.exp(log_a-c*vol**2-z*w)
    call = df*(fwd-math.sqrt(fwd*strike)*integral*step/math.pi)
    return call - df*(fwd-strike) if put else call


def near(x, y, tol=3e-8):
    assert abs(float(x)-float(y)) < tol, (x, y, tol)


def main(exe):
    exe = str(Path(exe).resolve())
    mode = "--heston-hw=only"
    with tempfile.TemporaryDirectory(prefix="qf heston hw ") as temp:
        base = Path(temp)
        pos, scn, mod, cur, div, ex = [base / (n+".csv") for n in ("pos","scn","mod","cur","div","ex")]
        fixture = Path(__file__).resolve().parents[1] / "fixtures" / "hybrid_heston_csv"
        for target, name in ((pos,"positions"),(scn,"scenarios"),(mod,"model"),(cur,"curves")):
            target.write_bytes((fixture / (name+".csv")).read_bytes())
        with mod.open(newline="") as f:
            asof = dt.date.fromisoformat(next(csv.DictReader(f))["valuation"])
        with pos.open(newline="") as f:
            early, late = [dt.date.fromisoformat(r["expiry"]) for r in csv.DictReader(f)]
        t1, t2 = (early-asof).days/365, (late-asof).days/365
        assert t2 == 3.0, "rate-model pair is matched at three years"
        with cur.open(newline="") as f:
            factors = {(r["kind"], r["date"]): float(r["discount_factor"]) for r in csv.DictReader(f)}
        dr1, dr2, dq1, dq2 = (factors[kind,day.isoformat()]
                             for kind in ("rate","yield") for day in (early,late))
        curves = cur.read_text()
        div.write_text(f"scenario,ex_date,amount\nBASE,{early},2\n")
        ex.write_text(f"id,date\nlong,{early}\n")

        def model(a, eta, rho=0):
            mod.write_text("valuation,spot,rate,yield,v0,kappa,theta,vol_of_vol,rho_sv,hw_a,hw_vol,rho_sr,"
                           "training,pricing,steps,seed\n"
                           f"{asof},100,.04,.012,.0676,1.15,.048,.49,0,{a},{eta},{rho},64,16000,48,173\n")

        def run(flag=mode, exercise="-", cash="-", code=0):
            p = subprocess.run([exe,str(pos),str(scn),str(mod),str(exercise),str(cur),str(cash),flag],
                               capture_output=True, text=True, check=False)
            assert p.returncode == code, (p.returncode, p.stderr, p.stdout)
            rows = list(csv.DictReader(io.StringIO(p.stdout)))
            assert len(rows) == 9 and all(None not in r and None not in r.values() for r in rows), p.stdout
            return {(r["scenario"], r["id"]): r for r in rows}

        for a, eta in ((.25,.065),(1,.1186171995713275),(.25,0)):
            model(a, eta)
            rows = run()
            baseline = None
            for name, spot, vol, rb, qb in (("BASE",100,.26,0,0),("joint",94,.34,0,0),
                                            ("carry",100,.26,.004,-.002)):
                call = cir_price(t1,spot,100,vol,dr1*math.exp(-rb*t1),dq1*math.exp(-qb*t1),a,eta)
                put = cir_price(t2,spot,105,vol,dr2*math.exp(-rb*t2),dq2*math.exp(-qb*t2),a,eta,put=True)
                if baseline is None:
                    baseline = call-2*put
                near(rows[name,"short"]["heston_hw_unit_price"],call)
                near(rows[name,"long"]["heston_hw_unit_price"],put)
                near(rows[name,"TOTAL"]["heston_hw_pnl"],call-2*put-baseline)
                assert rows[name,"TOTAL"]["heston_hw_model"] == "same_model"
            if a==.25 and eta>0:
                base_rows = rows
            if a==1:
                near(rows["BASE","long"]["heston_hw_unit_price"],base_rows["BASE","long"]["heston_hw_unit_price"])
                assert float(rows["BASE","short"]["heston_hw_unit_price"]) > float(
                    base_rows["BASE","short"]["heston_hw_unit_price"]) + 0.02
        model(.25,0,-.4)
        assert run() == rows  # Correlation has no effect without a rate shock.
        model(.25,.065)
        compare = run("--heston-hw=compare")
        for key, row in compare.items():
            near(row["heston_hw_position_value"], base_rows[key]["heston_hw_position_value"])
            near(row["mc_minus_heston_hw_pnl"],float(row["pnl"])-float(row["heston_hw_pnl"]))
        for s in ("BASE", "joint", "carry"):
            total = compare[s,"TOTAL"]
            assert abs(float(total["mc_minus_heston_hw_position_value"])) < 5*float(total["portfolio_se"]) + .03
        partial = run(cash=div,code=2)
        assert partial["BASE","short"]["heston_hw_status"] == "ok"
        assert partial["BASE","long"]["heston_hw_status"] == "cash_dividend_not_analytic"
        assert partial["BASE","TOTAL"]["heston_hw_position_value"] == ""
        assert run(exercise=ex,code=2)["BASE","long"]["heston_hw_status"] == "early_exercise_not_analytic"
        cur.write_text("\n".join(line for line in curves.splitlines() if str(late) not in line) + "\n")
        uncovered = run(code=2)
        assert uncovered["BASE","short"]["heston_hw_status"] == "ok"
        assert uncovered["BASE","long"]["heston_hw_status"] == "beyond_curve_last_pillar"
        cur.write_text(curves)
        model(.25,.065,-.4)
        rejected = run(code=2)
        assert rejected["BASE","short"]["heston_hw_status"] == "correlated_rates_not_analytic"
        assert rejected["BASE","short"]["heston_hw_unit_price"] == ""
        compare = run("--heston-hw=compare")
        assert compare["BASE","TOTAL"]["status"] == "ok"
        assert compare["BASE","TOTAL"]["mc_minus_heston_hw_pnl"] == ""
    print("Heston–Hull–White CSV: independent CIR prices, scenarios and eligibility passed")


if __name__ == "__main__":
    main(sys.argv[1])
