import numpy as np
from scipy.stats import poisson
from scipy.optimize import minimize_scalar
import figstyle as fs, matplotlib.pyplot as plt
l0,l1=2.,4.;thr=(l1-l0)/np.log(l1/l0);print('thr per window',thr)
D01=(l0*np.log(l0/l1)+l1-l0)/np.log(2);D10=(l1*np.log(l1/l0)+l0-l1)/np.log(2);print('D01',D01,'D10',D10)
lz=lambda s:l0**(1-s)*l1**s-(1-s)*l0-s*l1
r=minimize_scalar(lz,bounds=(0,1),method='bounded');C=-r.fun/np.log(2);print('s*',r.x,'C',C)
def err(n):
    k=int(np.floor(n*thr))  # decide H1 if S>n*thr  i.e. S>=k+1 (if n*thr integer need care)
    a=poisson.sf(k,n*l0);b=poisson.cdf(k,n*l1);return a,b,(a+b)/2
for n in (1,2,3,5,10):print(n,err(n),'S threshold >',n*thr)
n=np.arange(1,60);P=np.array([err(k)[2] for k in n]);nn=n[np.argmax(P<=1e-3)];print('n Pe<=1e-3',nn,err(nn),'log2(1e3)/C',np.log2(1e3)/C)
a=np.array([err(k)[0] for k in n]);b=np.array([err(k)[1] for k in n])
rng=np.random.default_rng(0);m=500000;print('MC n=3',(rng.poisson(l0*3,m)>3*thr).mean(),(rng.poisson(l1*3,m)<=3*thr).mean())
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.semilogy(n,a,'k-',label=r'false alarm $\alpha_n$');ax.semilogy(n,b,'r--',label=r'miss $\beta_n$');ax.semilogy(n,P,'b-.',label=r'mean error $P_e$');ax.semilogy(n,.5*2.0**(-n*C),'c:',label=r'$\frac{1}{2}2^{-nC}$')
ax.axhline(1e-3,color='0.6',ls=':');ax.set_xlabel('number of windows $n$');ax.set_ylabel('error probability');ax.legend(fontsize=8);ax.set_ylim(1e-8,1)
fig.tight_layout();fs.save(fig,'ch03_more3_poisson',params=dict(l0=l0,l1=l1))
