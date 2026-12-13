"""Independent Gaussian quadrature and CLI regressions for the stopped control."""
import csv
import datetime as dt
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

EXE = Path(sys.argv[1]).resolve()
FIX = Path(__file__).resolve().parents[1] / "fixtures" / "hybrid_stopping_cv_csv"


def cdf(z):
    return math.erfc(-z / math.sqrt(2)) / 2


def pdf(z):
    return math.exp(-z*z/2) / math.sqrt(2*math.pi)


def put(stock, k, disc, carry, sd):
    f = stock * carry / disc
    d1 = math.log(f/k) / sd + sd/2
    return disc * (k*cdf(sd-d1) - f*cdf(-d1))


def simpson(f, a, b, n):
    step = (b-a)/n
    return (f(a) + f(b) + 4*sum(f(a+j*step) for j in range(1,n,2))
            + 2*sum(f(a+j*step) for j in range(2,n,2))) * step/3


def oracle(u, t, rho, stock, r, q, eta=.06):
    """Integrate the exact one-date exercise policy under the u-forward measure.

    The MC uses a different measure; the value is unchanged. At u the
    joint log-stock/short-rate normal is derived from the OU integrals.
    The bond variance tilt is fixed by E^u[P(u,T)] = P(0,T)/P(0,u).
    """
    a, sig, k = .25, .23, 105
    def b(x):
        return -math.expm1(-a*x)/a

    def var(x):
        return (sig**2*x + eta**2*(x-2*b(x)+b(2*x)/2)/a**2
                + 2*rho*eta*sig*(x-b(x))/a)

    sd_r = eta*math.sqrt(b(2*u)/2)
    cov = eta**2*(b(u)-b(2*u)/2)/a + rho*eta*sig*b(u)
    loading = cov/sd_r if sd_r else 0
    stock_sd = math.sqrt(var(u)-loading**2)
    log_center = math.log(stock)+(r-q)*u-var(u)/2
    elapsed = t-u
    bond_loading = -b(elapsed)*sd_r
    carry = math.exp(-q*elapsed)
    sd = math.sqrt(var(elapsed))
    euro = put(stock,k,math.exp(-r*t),math.exp(-q*t),math.sqrt(var(t)))

    def early_premium(z):
        bond = math.exp(-r*elapsed+bond_loading*z-bond_loading**2/2)
        center = log_center+loading*z

        def premium(y):
            s = math.exp(center+stock_sd*y)
            return max(0., k-s) - put(s,k,bond,carry,sd)

        # Integrate only the exercise interval. At very low rates there
        # need not be any exercise, even when the option is in the money.
        lo, hi = -9., min(9., (math.log(k)-center)/stock_sd)
        if hi <= lo or premium(lo)<=0:
            return 0.
        if premium(hi)<0:
            for _ in range(50):
                mid = (lo+hi)/2
                if premium(mid)>0:
                    lo = mid
                else:
                    hi = mid
        return pdf(z)*simpson(lambda y: max(0.,premium(y))*pdf(y), -9., hi, 200)

    return euro+math.exp(-r*u)*simpson(early_premium,-9.,9.,240), euro


def near(x, y, tol):
    assert abs(float(x)-float(y))<=tol, (x,y,tol)


with tempfile.TemporaryDirectory(prefix="qf stopping cv ") as tmp:
    d = Path(tmp)
    pos, scn, mod, ex = [d/(n+".csv") for n in ("positions","scenarios","model","exercise")]
    for path in (pos, scn, mod, ex):
        path.write_bytes((FIX/path.name).read_bytes())
    header, short, long = pos.read_text().splitlines()
    model_header, data = mod.read_text().splitlines()
    model = data.split(",")
    expiry = (dt.date.fromisoformat(short.split(",")[3])-dt.date.fromisoformat(model[0])).days/365
    early = (dt.date.fromisoformat(ex.read_text().splitlines()[1].split(",")[1])
             -dt.date.fromisoformat(model[0])).days/365

    def set_model(rho, eta=.06, **fields):
        f = model[:]
        f[10],f[11] = str(eta),str(rho)
        for name, value in fields.items():
            f[model_header.split(",").index(name)] = str(value)
        mod.write_text(model_header+"\n"+",".join(f)+"\n")

    def run(flag="",exercise=ex, curves="-", cash="-"):
        args = [EXE,pos,scn,mod,exercise,curves,cash]
        if flag:
            args.append(flag)
        proc = subprocess.run(list(map(str,args)),capture_output=True,text=True,check=False)
        assert proc.returncode==0, (proc.stderr,proc.stdout)
        rows = list(csv.DictReader(io.StringIO(proc.stdout)))
        assert rows and all(None not in row and None not in row.values() for row in rows)
        return {(r["scenario"],r["id"]):r for r in rows}

    def total(rows):
        return [rows[s,"TOTAL"] for s in ("BASE","shock")]

    def check_controls(rows, base, stress, max_pnl_se=.006):
        r0,r1 = total(rows)
        assert r0["stopping_cv"]==r1["stopping_cv"]=="applied"
        assert 0<float(r1["paired_pnl_se"])<max_pnl_se
        for row, (price, euro) in zip((r0,r1),(base,stress)):
            near(row["position_value"],price,4*float(row["portfolio_se"])+.018)
            near(row["cv_pilot_mean"],euro,3.5*float(row["cv_pilot_se"]))
        near(r1["cv_pilot_pnl"],stress[1]-base[1],3.5*float(r1["cv_pilot_pnl_se"]))
        near(r1["pnl"],stress[0]-base[0],4*float(r1["paired_pnl_se"])+.009)
        near(r1["pnl"],float(r1["position_value"])-float(r0["position_value"]),2e-11)

    # Hold the short claim fixed while changing only the simulated horizon.
    # The raw weighted control mean must not change; a centered output alone
    # can obscure an incorrect short-expiry conditional bond.
    for rho in (-.45,.45,0):
        eta = .06 if rho else 0
        set_model(rho,eta)
        base = oracle(early,expiry,rho,100,.04,.012,eta)
        stress = oracle(early,expiry,rho,94,.052,.024,eta)
        if rho==-.45:
            near(base[0],12.35042264,3e-5)
            near(stress[0],15.38749029,3e-5)
        for book in ((header,short),(header,short,long)):
            pos.write_text("\n".join(book)+"\n")
            stop = run("--stopping-cv")
            check_controls(stop,base,stress)
            if rho==-.45:
                terminal = run("--european-cv")
                v = float(stop["shock","TOTAL"]["paired_pnl_se"])
                w = float(terminal["shock","TOTAL"]["paired_pnl_se"])
                assert v < w*.28, (v,w)
                print(f"{len(book)-1} legs: terminal vs stopped paired P&L SE {w:.8f} -> {v:.8f}")

    # Curves with a different rate and yield slope up to exercise, but
    # with identical maturity factors: raw European means still agree.
    set_model(-.45)
    curve = d/"curves.csv"
    data = ["scenario,kind,date,discount_factor"]
    for kind,r,m in (("rate",.04,.07),("yield",.012,.004)):
        data.append(f"BASE,{kind},2027-06-06,{math.exp(-m*early):.16g}")
        data.append(f"BASE,{kind},2028-12-05,{math.exp(-r*expiry):.16g}")
        data.append(f"BASE,{kind},2033-12-04,{math.exp(-r*7):.16g}")
    curve.write_text("\n".join(data)+"\n")
    r0,r1 = total(run("--stopping-cv",curves=curve))
    base = oracle(early,expiry,-.45,100,.04,.012)
    stress = oracle(early,expiry,-.45,94,.052,.024)
    near(r0["cv_pilot_mean"],base[1],3.5*float(r0["cv_pilot_se"]))
    near(r1["cv_pilot_pnl"],stress[1]-base[1],3.5*float(r1["cv_pilot_pnl_se"]))

    # With no early dates, both controls must use the same expiry sample.
    terminal = run("--european-cv",exercise="-")
    stopped = run("--stopping-cv",exercise="-")
    diagnostic_keys = ("cv_pilot_mean","cv_pilot_se","cv_pilot_pnl","cv_pilot_pnl_se")
    for key,row in stopped.items():
        row["european_cv"] = row.pop("stopping_cv")
        for col in diagnostic_keys:
            row.pop(col)
        assert row==terminal[key], (row,terminal[key])

    # Multiple stopping dates with a signed book. Only the Bermudan
    # shadows belong in the control, not the actual European hedge.
    hedge = long.replace(",0,1,",",-0.3,1,")
    call = short.replace("short,P,105", "call,C,95").replace(",1,1,",",-0.5,1,")
    pos.write_text("\n".join((header,short,call,hedge))+"\n")
    ex.write_text("id,date\nshort,2027-06-06\nshort,2028-06-06\ncall,2027-06-06\ncall,2028-06-06\n")
    set_model(-.45,training=16000,pricing=35000)
    ended = run("--european-cv")
    stopped = run("--stopping-cv")
    exact = run("--bsm-hw=only",exercise="-")
    for scenario in ("BASE","shock"):
        row = stopped[scenario,"TOTAL"]
        assert row["stopping_cv"]=="applied"
        assert stopped[scenario,"long"]["stopping_cv"]=="not_applied"
        for leg in ("short","call"):
            assert stopped[scenario,leg]["stopping_cv"]=="applied"
            assert stopped[scenario,leg]["early_exercise_fraction"]==ended[scenario,leg]["early_exercise_fraction"]
        near(row["pnl"],sum(float(stopped[scenario,leg]["pnl"]) for leg in ("short","call","long")),1e-11)
        # Compare with the analytic European engine on the two-date book
        # with exercise turned off. The third (hedge) leg is excluded.
        expected = sum(float(exact[scenario,leg]["bsm_position_value"]) for leg in ("short","call"))
        near(row["cv_pilot_mean"],expected,4*float(row["cv_pilot_se"]))

    # Time-zero exercise is deterministic conditional on training.
    # Its stopped European cash flow is the analytic anchor on every path.
    pos.write_text(header+"\n"+short.replace(",105,",",200,")+"\n")
    ex.write_text("id,date\nshort,2026-12-06\n")
    set_model(-.45,training=4096,pricing=8192)
    for scenario,intrinsic in (("BASE",100),("shock",106)):
        row=run("--stopping-cv")[scenario,"TOTAL"]
        near(row["position_value"],intrinsic,1e-12)
        near(row["portfolio_se"],0,1e-12)
        near(row["cv_pilot_se"],0,1e-12)
        assert row["stopping_cv"]=="not_applied"

    # Stochastic variance and positive cash affecting the claim are
    # ineligible; an otherwise eligible but clipped grid also falls back.
    ex.write_bytes((FIX/"exercise.csv").read_bytes())
    pos.write_bytes((FIX/"positions.csv").read_bytes())
    for config in (dict(vol_of_vol=.3),
                   dict(v0=.003**2,theta=.003**2,steps=2,hw_vol=.09,rho_sv=.99),
                   {}):
        cash = "-"
        if not config:
            cash = d/"cash.csv"
            cash.write_text("scenario,ex_date,amount\nBASE,2027-06-06,2\n")
        set_model(.13,training=4096,pricing=8192,**config)
        raw = run(cash=cash)
        for key,row in run("--stopping-cv",cash=cash).items():
            assert row.pop("stopping_cv")=="not_applied"
            for col in ("cv_beta","cv_pilot_paths",*diagnostic_keys):
                row.pop(col)
            assert row==raw[key], (row,raw[key])
print("Stopping CV: exact-policy quadrature, raw control means, both horizons and eligibility passed")
