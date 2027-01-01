import numpy as np
from scipy import stats
rng=np.random.default_rng(0)
def ar1(n,phi):
    x=np.zeros(n); e=rng.normal(size=n)*np.sqrt(1-phi**2); x[0]=rng.normal()
    for i in range(1,n): x[i]=phi*x[i-1]+e[i]
    return x
def boot_iid(x,B=500): return np.array([x[rng.integers(0,len(x),len(x))].mean() for _ in range(B)])
def boot_block(x,b,B=500):
    n=len(x); nb=int(np.ceil(n/b)); out=[]
    for _ in range(B):
        st=rng.integers(0,n-b+1,nb); out.append(np.concatenate([x[s:s+b] for s in st])[:n].mean())
    return np.array(out)
n=500; phi=0.9; cov={'iid bootstrap':0,'moving-block bootstrap (b=50)':0}; w={'iid bootstrap':[],'moving-block bootstrap (b=50)':[]}
for r in range(300):
    x=ar1(n,phi)
    for name,bs in (('iid bootstrap',boot_iid(x)),('moving-block bootstrap (b=50)',boot_block(x,50))):
        lo,hi=np.percentile(bs,[2.5,97.5]); cov[name]+=(lo<=0<=hi); w[name].append(hi-lo)
print('AR(1) phi=0.9, n=500, true mean 0: coverage of nominal 95%% percentile intervals over 300 series; effective n = n(1-phi)/(1+phi) = %.0f'%(n*0.1/1.9))
for k in cov: print(' %-32s coverage %.2f  mean width %.3f'%(k,cov[k]/300,np.mean(w[k])))
print(' theory: sd of mean = sqrt((1+phi)/(1-phi)/n) = %.3f -> 95%% width %.3f'%(np.sqrt(19/n),2*1.96*np.sqrt(19/n)))
# max statistic
n=100; x=rng.normal(size=n); same=np.mean([np.max(x[rng.integers(0,n,n)])==x.max() for _ in range(20000)]); print('bootstrap max equals sample max with prob %.3f (theory 1-(1-1/n)^n=%.3f -> 0.632)'%(same,1-(1-1/n)**n))
# small-sample accuracy: 27/30 correct
k,nn=27,30; y=np.r_[np.ones(k),np.zeros(nn-k)]; bs=np.array([y[rng.integers(0,nn,nn)].mean() for _ in range(20000)]); print('27/30: percentile bootstrap 95%% CI [%.3f,%.3f]; Wilson [%.3f,%.3f]; Clopper-Pearson [%.3f,%.3f]'%(*np.percentile(bs,[2.5,97.5]),*stats.binomtest(k,nn).proportion_ci(0.95,method='wilson'),*stats.binomtest(k,nn).proportion_ci(0.95,method='exact')))
k,nn=30,30; print('30/30 correct: bootstrap resamples all-correct always -> CI [1,1]; Clopper-Pearson lower bound %.3f ; rule of three 1-3/n = %.3f'%(stats.binomtest(k,nn).proportion_ci(0.95,method='exact')[0],1-3/30))
