import numpy as np, time, warnings, os, sys
os.environ['LOKY_MAX_CPU_COUNT']='16'
warnings.filterwarnings('ignore')
from scratch import *
from sklearn.datasets import make_blobs
rng=np.random.default_rng(0)
Xb,_=make_blobs(2000,centers=5,cluster_std=1.2,random_state=3)
res=np.array([kmeans(Xb,5,np.random.default_rng(s),'++')[2] for s in range(100)]); print('kmeans++ frac at optimum',(res<5560).mean(), np.median(res))
res=np.array([kmeans(Xb,5,np.random.default_rng(s),'rand')[2] for s in range(100)]); print('rand frac at optimum',(res<5560).mean())
# CV random vs blocked with autocorrelated data
from sklearn.model_selection import KFold, cross_val_score, TimeSeriesSplit, GroupKFold, cross_val_predict
from sklearn.ensemble import RandomForestRegressor
from sklearn.neighbors import KNeighborsRegressor
from sklearn.linear_model import Ridge
n=2000; t=np.arange(n)
# AR(1) slowly varying latent -> features are noisy copies of latent; target is unrelated feature-wise to future
def make(seed):
    r=np.random.default_rng(seed); z=np.zeros(n)
    for i in range(1,n): z[i]=0.995*z[i-1]+r.standard_normal()*0.1
    X=np.c_[z+0.05*r.standard_normal(n), r.standard_normal(n)]; y=z+0.05*r.standard_normal(n)   # y dependent on latent
    return X,y
# a harder case: target is a smooth slowly varying process unrelated to features except time-correlated confounder
def make2(seed):
    r=np.random.default_rng(seed); 
    def ar(): 
        z=np.zeros(n)
        for i in range(1,n): z[i]=0.99*z[i-1]+r.standard_normal()*0.14
        return z
    X=np.c_[ar(),ar(),ar()]; y=ar(); return X,y   # independent of X
out={'kfold':[],'blocked':[],'ts':[]}
for s in range(10):
    X,y=make2(s); m=KNeighborsRegressor(5)
    out['kfold'].append(cross_val_score(m,X,y,cv=KFold(5,shuffle=True,random_state=0),scoring='r2').mean())
    out['blocked'].append(cross_val_score(m,X,y,cv=KFold(5,shuffle=False),scoring='r2').mean())
    out['ts'].append(cross_val_score(m,X,y,cv=TimeSeriesSplit(5),scoring='r2').mean())
for k,v in out.items(): print(k,'R2 mean %.3f sd %.3f'%(np.mean(v),np.std(v)))
# purged gap? skip
# pipeline leakage: target encoding / scaling small effect; feature selection effect already in ch33. 
# Amdahl + joblib
from joblib import Parallel, delayed
def work(seed,n=1_500_000):
    r=np.random.default_rng(seed); s=0.0
    for _ in range(6): x=r.standard_normal(n); s+=np.sort(x)[n//2]
    return s
def timeit(f):
    t0=time.perf_counter(); f(); return time.perf_counter()-t0
if __name__=='__main__':
    tasks=range(32)
    T1=min(timeit(lambda:[work(s) for s in tasks]) for _ in range(2)); print('serial',T1)
    for p in (1,2,4,8,16):
        t=min(timeit(lambda:Parallel(n_jobs=p)(delayed(work)(s) for s in tasks)) for _ in range(2)); print('procs',p,'time %.3f speedup %.2f eff %.2f'%(t,T1/t,T1/t/p))
