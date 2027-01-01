from figstyle import *
from scipy.stats import norm
d=0.5; ns=np.arange(1,601)
bayes=norm.cdf(-np.sqrt(ns)*d/2); beta=norm.cdf(norm.isf(0.05)-np.sqrt(ns)*d)
print('n for Bayes 1e-3',np.argmax(bayes<1e-3)+1,'n for beta 1e-3 at alpha .05',np.argmax(beta<1e-3)+1,'C',d**2/8,'D',d**2/2)
print('rates n=600',-np.log(bayes[-1])/600,-np.log(beta[-1])/600)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].semilogy(ns,bayes,'k',label=r'Bayes error $\Phi(-\sqrt{n}\,d/2)$'); ax[0].semilogy(ns,beta,'r--',label=r'miss prob. $\beta_n$ at $\alpha=0.05$'); ax[0].semilogy(ns,np.exp(-ns*d**2/8),'k:',lw=1,label=r'$\mathrm{e}^{-nC}$'); ax[0].semilogy(ns,np.exp(-ns*d**2/2),'r:',lw=1,label=r'$\mathrm{e}^{-nD}$')
ax[0].set_ylim(1e-12,1.5); ax[0].set_xlabel(r'number of samples $n$'); ax[0].set_ylabel('error probability'); ax[0].legend(fontsize=7,loc='lower left')
ax[1].plot(ns,-np.log(bayes)/ns,'k',label=r'$-\frac{1}{n}\ln$ Bayes error'); ax[1].plot(ns,-np.log(beta)/ns,'r--',label=r'$-\frac{1}{n}\ln\beta_n$'); ax[1].axhline(d**2/8,color='k',ls=':'); ax[1].axhline(d**2/2,color='r',ls=':')
ax[1].set_ylim(0,0.25); ax[1].set_xlabel(r'number of samples $n$'); ax[1].set_ylabel('exponent [nat per sample]'); ax[1].legend(fontsize=7.5,loc='upper right')
fig.tight_layout(); save(fig,'ch03_more2_gausstest',params=dict(d=d))
