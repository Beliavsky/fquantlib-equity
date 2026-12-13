"""Regenerate three-factor Bermudan finite-difference references with QuantLib 1.41."""
import QuantLib as q
if q.__version__ != '1.41':
    raise RuntimeError('Use QuantLib 1.41 to reproduce the fixture')
print('rho_sr,t_grid,x_grid,v_grid,r_grid,side,strike,price', flush=True)
d=q.Date(2,1,2025)
q.Settings.instance().evaluationDate=d
dc=q.Actual365Fixed()
rf=q.YieldTermStructureHandle(q.FlatForward(d,.06,dc))
dq=q.YieldTermStructureHandle(q.FlatForward(d,.05,dc))
equity=q.HestonModel(q.HestonProcess(rf,dq,q.QuoteHandle(q.SimpleQuote(100)),.04,1.3,.045,.34,-.45))
rates=q.HullWhiteProcess(rf,.15,.035)
for rho in (-.5,.5):
 for grid in [(40,75,25,13),(80,125,41,19),(120,165,53,25)]:
  engine=q.FdHestonHullWhiteVanillaEngine(equity,rates,rho,*grid)
  for side,k in [(-1,105.),(1,90.)]:
   opt=q.VanillaOption(q.PlainVanillaPayoff(side,k),q.BermudanExercise([d+183,d+365,d+730]))
   opt.setPricingEngine(engine)
   print(rho,*grid,side,k,opt.NPV(),sep=',',flush=True)
