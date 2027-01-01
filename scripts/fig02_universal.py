from figstyle import *
from scipy.special import gammaln
from scipy.stats import binom
p=0.1; Hp=-p*np.log2(p)-(1-p)*np.log2(1-p)
ns=np.unique(np.logspace(1,3.4,40).astype(int)); R2=[];RK=[];RB=[]
for n in ns:
    k=np.arange(n+1); w=binom.pmf(k,n,p); lC=(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)
    two=np.log2(n+1)+lC; kt=-(gammaln(k+.5)+gammaln(n-k+.5)-gammaln(.5)**2-gammaln(n+1))/np.log(2)
    R2.append(w@two-n*Hp); RK.append(w@kt-n*Hp)
    tt=k/n; Hh=np.where((k>0)&(k<n),-tt*np.log2(np.clip(tt,1e-300,1))-(1-tt)*np.log2(np.clip(1-tt,1e-300,1)),0); RB.append(w@(n*Hh)-n*Hp)
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(ns,R2,'k-o',ms=3,label='two-part type code'); ax.plot(ns,RK,'r-',label=r'Bayes mixture (KT) code')
ax.plot(ns,np.log2(ns+1),'k:',lw=0.9,label=r'$\log_2(n+1)$'); ax.plot(ns,0.5*np.log2(ns),'b--',lw=1,label=r'$\frac{1}{2}\log_2 n$')
ax.set_xscale('log'); ax.set_xlabel('block length $n$'); ax.set_ylabel(r'redundancy $\mathbb{E}L_n-nH(P)$ [bit]'); ax.legend(fontsize=7,loc='upper left'); ax.set_xlim(10,2500); ax.set_ylim(0,13)
save(fig,'ch02_universal',params=dict(p=p)); print(R2[-1],RK[-1],0.5*np.log2(ns[-1]),RB[-1])
