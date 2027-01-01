from figstyle import *
from scipy.special import gammaln
n=100;p=0.1; k=np.arange(n+1)
lC=gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1); lC/=np.log(2)
lq=(k*np.log2(p)+(n-k)*np.log2(1-p)); lP=lC+lq
H=-(p*np.log2(p)+(1-p)*np.log2(1-p)); print('nH',n*H,'P(k=0)',2**lP[0],'P(k=10)',2**lP[10],'seqprob k=0',2**lq[0],'k=10',2**lq[10],lq[10])
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(k,-lq,'k',label=r'$-\log_2$ probability of one sequence'); ax[0].axhline(n*H,color='r',ls='--',lw=1,label=r'$nH=46.9$')
ax[0].plot(k,lC,'b',ls=LS[2],label=r'$\log_2 C(n,k)$ (number of sequences)')
ax[0].set_xlabel(r'number of ones $k$ in $n=100$ bits'); ax[0].set_ylabel('bits'); ax[0].legend(fontsize=7.5,loc='upper left'); ax[0].set_ylim(0,230)
ax[1].bar(k[:41],2**lP[:41],color='0.6',width=0.8); ax[1].set_xlabel(r'number of ones $k$'); ax[1].set_ylabel(r'$\Pr(\mathrm{k\ ones})$')
ax[1].annotate('all-zeros: $k=0$\n(most likely sequence)',xy=(0,2**lP[0]),xytext=(14,0.05),arrowprops=dict(arrowstyle='->'),fontsize=8)
fig.tight_layout(); save(fig,'ch01_more_typical',params=dict(n=n,p=p))
