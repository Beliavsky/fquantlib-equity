"""Optional comparison of the joint currency-price fit against SciPy."""
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.optimize import least_squares
from scipy.special import ndtr

from generate_ssvi_fixture import KNOTS,MARKETS,write_quotes
from test_european_parity_chain import ARGS,FIX,invoke


def main():
    k = np.array(KNOTS)[None,:]
    pv = np.array([d*f for _,d,f,_ in MARKETS])[:,None]
    cases = [([(-.7,.66,.28),(.45,.56,.22),(-.45,.74,.32)],[.10,.06,.17]),
             ([(-.2,.45,.19),(-.52,.75,.37),(-.35,.88,.46)],[.039,.09,.17]),
             ([(.44,.66,.25),(-.1,.49,.1),(.52,.78,.42)],[.04,.065,.10])]
    for p,t in cases:
        markets = [(e,d,f,user_theta) for (e,d,f,_),user_theta in zip(MARKETS,t)]
        with TemporaryDirectory() as folder:
            q = Path(folder)/"panel.csv"
            write_quotes(q,p,markets)
            rows,_ = invoke("european_parity_chain",q,FIX/"example_svi_calendar_rates.csv",*ARGS,"--ssvi")
        assert all(r["status"] == "ok" for r in rows),rows
        target = np.array([float(r["repaired_call"]) for r in rows]).reshape(3,-1)

        def residual(x):
            rho,eta,gamma = x[:3]
            theta = np.cumsum(x[3:])[:,None]
            z = k*eta/(theta**gamma*(1+theta)**(1-gamma))
            w = theta*(1+rho*z+np.sqrt(1+2*rho*z+z*z))/2
            sd = np.sqrt(w)
            d1 = -k/sd+sd/2
            return (pv*(ndtr(d1)-np.exp(k)*ndtr(d1-sd))-target).ravel()

        bounds = ([-.99,0,0,1e-8,0,0],[.99,1.4142,.5,16,16,16])
        best = np.inf
        for rho in (-.65,0.,.65):
            for gamma in (.05,.25,.45):
                fit = least_squares(residual,[rho,.65,gamma,.045,.04,.07],bounds=bounds,
                                    ftol=1e-12,xtol=1e-12,gtol=1e-12,max_nfev=1000)
                best = min(best,np.sqrt(np.mean(fit.fun**2)))
        actual = float(rows[0]["panel_rms_price_error"])
        assert abs(actual-best)<1e-6,(actual,best)
        print(f"SSVI mixed-market price RMS: Fortran {actual:.9f}; SciPy {best:.9f}.")


if __name__ == "__main__":
    main()
