from figstyle import *
from scipy.special import xlogy
from scipy.optimize import brentq
D=lambda a,b: xlogy(a,a/b)+xlogy(1-a,(1-a)/(1-b))
def rplus(lam): return brentq(lambda r: D(r,0.5)-lam,0.5,1-1e-12)
q=np.linspace(0.5,0.95,300)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
r=np.linspace(0.001,0.999,600); ax[0].plot(r,D(r,0.5),'k',label=r'$D(\tau\|P_0)$, $P_0=$ Ber(0.5)')
lam=0.05; rp=rplus(lam); print('r+',rp,'r-',1-rp)
ax[0].axhline(lam,color='r',ls='--',label=r'threshold $\lambda=0.05$ nat'); ax[0].fill_between(r,0,lam,where=D(r,0.5)<=lam,color='0.85')
ax[0].set_xlabel(r'empirical fraction of ones $\tau_1$'); ax[0].set_ylabel('nat'); ax[0].set_ylim(0,0.4); ax[0].legend(fontsize=8,loc='upper center')
for lam,c,ls in ((0.02,'k','-'),(0.05,'r','--'),(0.1,'b','-.')):
    rp=rplus(lam); B=np.where(q>rp,D(rp,q),0.0); ax[1].plot(q,B,c,ls=ls,label=r'$\lambda=%.2f$'%lam)
    for qq in (0.7,): print(lam,'r+',rp,'B(0.7)',D(rp,qq) if qq>rp else 0,'n for 1e-3',np.log(1e3)/D(rp,qq),'n for typeI 1e-3',np.log(1e3)/lam)
ax[1].set_xlabel(r'true alternative $Q=\mathrm{Ber}(q)$, $q$'); ax[1].set_ylabel(r'type-II exponent $B_\lambda(Q)$ [nat]'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig,'ch03_more_hoeffding')
