import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
N=100;rng=np.random.default_rng(3);a=rng.standard_normal(N);a-=a.mean();a*=np.sqrt(0.725)/a.std();s2=a.var()
E,seeds=200,20;etas=np.array([0.04,0.02,0.01,0.005,0.0025])
def sim(eta,rr):
    out=[]
    for sd in range(seeds):
        r=np.random.default_rng(100+sd);th=1.;e=[]
        for ep in range(E):
            idx=r.permutation(N) if rr else r.integers(0,N,N)
            for i in idx: th-=eta*(th-a[i])
            if ep>=E//2: e.append(th*th)
        out.append(np.mean(e))
    return np.mean(out)
wr=[sim(e,0) for e in etas];rr=[sim(e,1) for e in etas]
fig,ax=plt.subplots();ee=np.logspace(np.log10(2e-3),np.log10(5e-2),50)
ax.loglog(ee,ee*s2/2,'k-',lw=0.8,label=r'$\eta s^2/2$')
ax.loglog(ee,ee**3*N**2*s2/24,'b--',lw=0.8,label=r'$\eta^3N^2s^2/24$')
ax.loglog(etas,wr,'ko',mfc='none',label='with replacement')
ax.loglog(etas,rr,'rs',mfc='none',label='reshuffling')
ax.set_xlabel(r'step size $\eta$');ax.set_ylabel(r'mean-square error $\mathrm{E}(\theta-\theta^\star)^2$')
ax.set_xticks([2.5e-3,5e-3,1e-2,2e-2,4e-2]);ax.set_xticklabels(['0.0025','0.005','0.01','0.02','0.04'],rotation=0)
ax.minorticks_off();ax.legend()
fs.save(fig,'ch34_rr_wr',params=dict(N=N,s2=float(s2),epochs=E,seeds=seeds,etas=list(etas),seed=3))
print(wr,rr)
