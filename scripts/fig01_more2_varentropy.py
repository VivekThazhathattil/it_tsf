from figstyle import *
from scipy.special import gammaln
from scipy.stats import norm
p=0.1; H=-(p*np.log2(p)+(1-p)*np.log2(1-p)); V=p*(1-p)*np.log2((1-p)/p)**2; print('H',H,'V',V)
def minrate(n,eps):
    k=np.arange(n+1); lc=(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)); lp=k*np.log(p)+(n-k)*np.log(1-p)
    cls=np.exp(lc); mass=np.exp(lc+lp); cum=np.cumsum(mass); need=1-eps
    j=np.searchsorted(cum,need); prevm=cum[j-1] if j>0 else 0; prevc=np.sum(cls[:j])
    extra=(need-prevm)/np.exp(lp[j]) 
    return np.log2(prevc+extra)/n
ns=np.array([20,40,80,160,320,640,1280])
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
for eps,c,ls in [(0.1,'k','-'),(0.001,'r','--')]:
    ex=np.array([minrate(n,eps) for n in ns]); q=norm.isf(eps)
    g1=H+np.sqrt(V/ns)*q; g2=g1-0.5*np.log2(ns)/ns
    ax[0].plot(ns,ex,color=c,ls=ls,marker='o',ms=3,label=rf'exact, $\epsilon={eps}$'); ax[0].plot(ns,g1,color=c,ls=':',lw=1)
    print(eps,'exact',ex,'g1',g1,'g2',g2)
    ax[1].plot(ns,(ex-H)*np.sqrt(ns),color=c,ls=ls,marker='o',ms=3); ax[1].axhline(np.sqrt(V)*q,color=c,ls=':',lw=1)
ax[0].axhline(H,color='b',ls='-.',label=r'$h_b(p)$'); ax[0].set_xscale('log'); ax[0].set_xlabel(r'block length $n$'); ax[0].set_ylabel(r'$\frac{1}{n}\log_2$(smallest set size)'); ax[0].legend(fontsize=7.5)
ax[1].set_xscale('log'); ax[1].set_xlabel(r'block length $n$'); ax[1].set_ylabel(r'$\sqrt{n}\,(\mathrm{rate}-h_b)$ [bits]')
fig.tight_layout(); save(fig,'ch01_more2_varentropy',params=dict(p=p))
