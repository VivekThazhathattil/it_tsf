from figstyle import *
from scipy.special import gammaln
from scipy.stats import binom
h=lambda x:np.where((x>0)&(x<1),-x*np.log2(np.clip(x,1e-300,1))-(1-x)*np.log2(np.clip(1-x,1e-300,1)),0.)
fig,ax=plt.subplots(1,2,figsize=(6.6,3.0))
x=np.linspace(0,1,401); ax[0].plot(x,h(x),'r-',label=r'$h_b(\tau)$')
for n,c,l in [(10,'k','--'),(50,'b','-.'),(200,'c',':')]:
    k=np.arange(n+1); ax[0].plot(k/n,(gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)/n,color=c,ls=l,lw=1.2,marker='o' if n==10 else None,ms=3,label=r'$n=%d$'%n)
ax[0].set_xlabel(r'$\tau(1)=k/n$'); ax[0].set_ylabel(r'$\frac{1}{n}\log_2|\mathcal{A}^n(\tau)|$ [bit]'); ax[0].set_xlim(0,1); ax[0].set_ylim(0,1); ax[0].legend(loc='lower center')
n=50; p=0.3; k=np.arange(n+1); t=k/n
D=t*np.log2(np.clip(t,1e-300,1)/p)+(1-t)*np.log2(np.clip(1-t,1e-300,1)/(1-p)); pm=binom.pmf(k,n,p)
ax[1].semilogy(t,pm,'ko',ms=3.5,label=r'exact $P^n(\mathcal{A}^n(\tau))$'); ax[1].semilogy(t,2.**(-n*D),'r-',label=r'$2^{-nD(\tau\|P)}$')
ax[1].semilogy(t,2.**(-n*D)/(n+1)**2,'b--',label=r'$(n+1)^{-2}2^{-nD(\tau\|P)}$'); ax[1].set_ylim(1e-16,3); ax[1].set_xlim(0,1)
ax[1].set_xlabel(r'$\tau(1)=k/n$'); ax[1].set_ylabel('probability of type class'); ax[1].legend(loc='lower center',fontsize=8)
ax[1].set_yticks(10.**np.arange(-16,1,4)); fig.tight_layout(); save(fig,'ch02_typeclass',params=dict(n=n,p=p))
