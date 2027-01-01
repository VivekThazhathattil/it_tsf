from figstyle import *
from scipy.special import gammaln
def lC(n,k): return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
def lml(n,k): 
    k=np.asarray(k,float); out=np.zeros_like(k); m=(k>0)&(k<n); out[m]=k[m]*np.log(k[m]/n)+(n-k[m])*np.log(1-k[m]/n); return out
def nml(n): k=np.arange(n+1); return np.log2(np.sum(np.exp(lC(n,k)+lml(n,k))))
def ktreg(n): k=np.arange(n+1); lkt=gammaln(k+.5)+gammaln(n-k+.5)-2*gammaln(.5)-gammaln(n+1); return (lml(n,k)-lkt)/np.log(2)
ns=np.unique(np.logspace(0.5,3.3,40).astype(int)); R=np.array([nml(n) for n in ns]); W=np.array([ktreg(n).max() for n in ns])
for n in (10,100,1000): print(n,nml(n),0.5*np.log2(n*np.pi/2),ktreg(n).max(),0.5*np.log2(n)+1)
n=100; k=np.arange(n+1)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(ns,R,'k',label='minimax (NML) regret'); ax[0].plot(ns,0.5*np.log2(ns*np.pi/2),'r--',label=r'$\frac{1}{2}\log_2\frac{n\pi}{2}$'); ax[0].plot(ns,W,'b-.',label='KT worst case'); ax[0].set_xscale('log')
ax[0].set_xlabel(r'block length $n$'); ax[0].set_ylabel('regret [bits]'); ax[0].legend(fontsize=7,loc='upper left')
ax[1].plot(k,ktreg(n),'b-.',label='KT'); ax[1].plot(k,np.full(n+1,nml(n)),'k',label='NML (equalizer)'); ax[1].set_xlabel(r'number of ones $k$ in $n=100$ bits'); ax[1].set_ylabel(r'$\log_2\frac{P_{\hat\theta(x^n)}(x^n)}{Q(x^n)}$ [bits]'); ax[1].legend(fontsize=7.5,loc='upper center'); ax[1].set_ylim(0,5)
fig.tight_layout(); save(fig,'ch03_more2_nml')
