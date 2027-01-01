import numpy as np
from scipy.optimize import brentq
import figstyle as fs, matplotlib.pyplot as plt
x=np.arange(1,7);H=lambda p:-(p[p>0]*np.log2(p[p>0])).sum()
def gibbs(m):
    f=lambda lam:(x*np.exp(-lam*x)).sum()/np.exp(-lam*x).sum()-m
    lam=brentq(f,-5,5) if abs(m-3.5)>1e-9 else 0.;w=np.exp(-lam*x);return w/w.sum(),lam
p45,lam=gibbs(4.5);print('mean 4.5: lambda',lam,'p',np.round(p45,4),'H',H(p45),'log2 6',np.log2(6))
# competitor with same mean: two-point-ish
c=np.array([.1,.1,.1,.1,.3,.3]);c=c/c.sum();print('competitor mean',(x*c).sum(),'H',H(c),'D(c||p*)',(c*np.log2(c/p45)).sum(),'H*-H',H(p45)-H(c))
c2=np.array([0.05,0.15,0.15,0.15,0.2,0.3]);c2/=c2.sum();print('c2 mean',(x*c2).sum())
# find competitor with exactly mean 4.5 via simple 3-parameter family
from scipy.optimize import minimize
q=np.array([.04,.10,.11,.16,.25,.34]);print('q mean',(x*q).sum(),'sum',q.sum(),'H',H(q),'D(q||p*)',(q*np.log2(q/p45)).sum(),'H*-H',H(p45)-H(q),'cross term',(q*np.log2(p45)).sum()-(p45*np.log2(p45)).sum())
ms=np.linspace(1.02,5.98,120);Hs=np.array([H(gibbs(m)[0]) for m in ms]);lams=np.array([gibbs(m)[1] for m in ms])
for m in (1.5,2.5,3.5,4.5,5.5):print(m,'H*',H(gibbs(m)[0]),'lam',gibbs(m)[1])
# Gaussian/exponential check numerically: max entropy given variance on a grid
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
w=.25;ax[0].bar(x-w,np.ones(6)/6,width=w,color='c',label='uniform ($\\langle k\\rangle=3.5$), $H=2.585$');ax[0].bar(x,p45,width=w,color='k',label='Gibbs, mean $4.5$, $H=%.3f$'%H(p45));ax[0].bar(x+w,q,width=w,color='r',label='other, mean $4.5$, $H=%.3f$'%H(q))
ax[0].set_xlabel('face $k$ of the die');ax[0].set_ylabel('probability');ax[0].legend(fontsize=7,loc='upper left');ax[0].set_ylim(0,.55)
ax[1].plot(ms,Hs,'k-',label='maximum entropy $H^\\ast(m)$');ax[1].axhline(np.log2(6),color='r',ls='--',lw=1,label='$\\log_2 6$');ax[1].plot([4.5],[H(p45)],'bs',label='$m=4.5$')
ax[1].set_xlabel('prescribed mean $m=\\langle k\\rangle$');ax[1].set_ylabel('largest possible entropy (bit)');ax[1].legend(fontsize=7.5,loc='lower center');ax[1].set_ylim(0,2.8)
fig.tight_layout();fs.save(fig,'ch02_more4_maxent')
