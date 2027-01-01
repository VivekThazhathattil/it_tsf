"""Particle swarm optimisation (constriction) on the 10-d Rastrigin function against random search and multistart gradient descent."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import minimize
d=10; f=lambda x:10*d+(x**2-10*np.cos(2*np.pi*x)).sum(-1)
def pso(seed,n=40,it=400,lo=-5.12,hi=5.12):
    r=np.random.default_rng(seed); chi=0.7298; c1=c2=1.49618
    x=r.uniform(lo,hi,(n,d)); v=np.zeros((n,d)); pb=x.copy(); pf=f(x); g=pb[pf.argmin()].copy(); hist=[]
    for t in range(it):
        v=chi*(v+c1*r.random((n,d))*(pb-x)+c2*r.random((n,d))*(g-x)); x=np.clip(x+v,lo,hi); fx=f(x); m=fx<pf; pb[m]=x[m]; pf[m]=fx[m]; g=pb[pf.argmin()].copy(); hist.append(pf.min())
    return np.array(hist)
H=np.array([pso(s) for s in range(30)]); budget=40*400
rs=[]
for s in range(30):
    r=np.random.default_rng(s); rs.append(np.minimum.accumulate(f(r.uniform(-5.12,5.12,(budget,d))))[39::40])
rs=np.array(rs)
gd=[]
for s in range(30):
    r=np.random.default_rng(s); best=1e9;used=0
    while used<budget:
        res=minimize(f,r.uniform(-5.12,5.12,d),method='L-BFGS-B'); used+=res.nfev; best=min(best,res.fun)
    gd.append(best)
print('PSO final median',np.median(H[:,-1]),'IQR',np.percentile(H[:,-1],[25,75]),'success(<1e-3)',(H[:,-1]<1e-3).mean())
print('random search final median',np.median(rs[:,-1]))
print('multistart L-BFGS (same evaluations, finite-diff counted) median',np.median(gd),'min',np.min(gd))
print('local-minimum count heuristics: Rastrigin 1-d minima in [-5.12,5.12]:',11,'-> 11^10 =',11**10)
ev=np.arange(1,401)*40
fig,ax=plt.subplots(); ax.semilogy(ev,np.median(H,0)+1e-12,'k-',label='PSO (median of 30 runs)'); ax.semilogy(ev,np.percentile(H,75,axis=0)+1e-12,'k:',lw=0.8); ax.semilogy(ev,np.percentile(H,25,axis=0)+1e-12,'k:',lw=0.8)
ax.semilogy(ev,np.median(rs,0),'r--',label='random search')
ax.set_xlabel('function evaluations'); ax.set_ylabel('best $f$ found'); ax.legend(); ax.set_ylim(1,1.2e2)
fs.save(fig,'ch34_ml_pso',params=dict(d=d,swarm=40,iters=400,chi=0.7298,c=1.49618))
