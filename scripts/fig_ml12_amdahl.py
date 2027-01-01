import sys,os,time,numpy as np
os.environ['LOKY_MAX_CPU_COUNT']='16'
import warnings; warnings.filterwarnings('ignore')
import figstyle
from figstyle import plt, LS
from joblib import Parallel, delayed
def work(seed,n=1_500_000):
    r=np.random.default_rng(seed); s=0.0
    for _ in range(6): s+=np.sort(r.standard_normal(n))[n//2]
    return s
def clock(f): t0=time.perf_counter(); f(); return time.perf_counter()-t0
if __name__=='__main__':
    nser,npar=4,32
    P=[1,2,4,8,16]; T={}
    tser=min(clock(lambda:[work(s) for s in range(100,100+nser)]) for _ in range(2)); tpar1=min(clock(lambda:[work(s) for s in range(npar)]) for _ in range(2))
    f=tser/(tser+tpar1); print('serial part %.2fs parallel part %.2fs f=%.3f'%(tser,tpar1,f))
    for p in P:
        T[p]=min(clock(lambda:(Parallel(n_jobs=p)(delayed(work)(s) for s in range(npar)),[work(s) for s in range(100,100+nser)])) for _ in range(2))
    T1=tser+tpar1; S=np.array([T1/T[p] for p in P]); print('speedups',dict(zip(P,np.round(S,2))))
    from scipy.optimize import curve_fit
    am=lambda p,s: 1/(s+(1-s)/p); popt,_=curve_fit(am,np.array(P,float),S,p0=[0.1]); print('fitted serial fraction',popt, 'predicted limit 1/f',1/f)
    pp=np.linspace(1,16,100); fig,ax=plt.subplots(figsize=(4.6,3.3))
    ax.plot(pp,pp,'k:',label='ideal'); ax.plot(pp,am(pp,f),'b--',label=f'Amdahl, measured $f={f:.2f}$'); ax.plot(pp,am(pp,popt[0]),'g-.',label=f'Amdahl fitted $f={popt[0]:.2f}$'); ax.plot(P,S,'ro',label='measured')
    ax.set_xlabel('worker processes $p$'); ax.set_ylabel('speed-up $T_1/T_p$'); ax.legend(fontsize=8)
    figstyle.save(fig,'ch33_ml_amdahl',source_data=['measured on this machine, joblib loky processes'],params=dict(nser=nser,npar=npar,f=f,fit=float(popt[0]),T=T))
