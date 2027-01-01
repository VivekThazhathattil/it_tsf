from figstyle import *
from scipy.special import gammaln
from scipy.stats import binom, norm
def h(p): return -(p*np.log2(p)+(1-p)*np.log2(1-p))
def lC2(n,k): return (gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
for p,c,ls in [(0.1,'k','-'),(0.3,'r','--'),(0.5,'b','-.')]:
    n=np.arange(10,2001,10); n=n[(n*p)%1<1e-9]; k=np.round(n*p)
    ex=lC2(n,k)-n*h(p); ap=-0.5*np.log2(2*np.pi*n*p*(1-p))
    ax[0].plot(n,ex,color=c,ls=ls,label=rf'exact, $p={p}$'); ax[0].plot(n,ap,color=c,ls=':',lw=0.9)
    if p==0.1: print('n=100',lC2(100,10),100*h(0.1),ex[n==100],ap[n==100],'rel err',(ex-ap)[n==100])
ax[0].set_xlabel(r'block length $n$'); ax[0].set_ylabel(r'$\log_2\binom{n}{np}-nh_b$ [bits]'); ax[0].legend(fontsize=7.5,loc='lower left')
n=100;p=0.1;k=np.arange(0,41);pm=binom.pmf(k,n,p);g=norm.pdf(k,n*p,np.sqrt(n*p*(1-p)))
ax[1].semilogy(k,pm,'ko',ms=3,label='exact binomial'); ax[1].semilogy(k,g,'r--',label='Laplace (Gaussian) approx.')
ax[1].set_ylim(1e-8,0.2); ax[1].set_xlabel(r'ones $k$ ($n=100$, $p=0.1$)'); ax[1].set_ylabel(r'$\Pr(k)$'); ax[1].legend(fontsize=7.5,loc='lower center')
print('tail k=25',binom.pmf(25,n,p),norm.pdf(25,10,3))
fig.tight_layout(); save(fig,'ch01_more2_stirling',params=dict(n=100,p=[0.1,0.3,0.5]))
