from figstyle import *
from scipy.stats import norm
def Db(p,q): return p*np.log(p/q)+(1-p)*np.log((1-p)/(1-q))
p=np.linspace(0.001,0.999,500); q=0.5; tv=abs(p-q); d=Db(p,q)
print('pinsker ok',np.all(tv<=np.sqrt(d/2)+1e-12),'BH ok',np.all(tv<=np.sqrt(1-np.exp(-d))+1e-12))
mu=np.linspace(0,5,300); tvg=2*norm.cdf(mu/2)-1; dg=mu**2/2
print('gauss mu=1',2*norm.cdf(.5)-1,np.sqrt(.25),'mu=4',2*norm.cdf(2)-1,np.sqrt(8/2))
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].plot(d,tv,'k',label='TV (Bernoulli pair)'); ax[0].plot(d,np.sqrt(d/2),'r--',label=r'Pinsker $\sqrt{D/2}$'); ax[0].plot(d,np.sqrt(1-np.exp(-d)),'b-.',label=r'$\sqrt{1-\mathrm{e}^{-D}}$')
ax[0].set_xlim(0,0.7); ax[0].set_ylim(0,1.05); ax[0].set_xlabel(r'$D(P\|Q)$ [nat], $Q=\mathrm{Ber}(1/2)$'); ax[0].set_ylabel('total variation'); ax[0].legend(fontsize=7.5,loc='lower right')
ax[1].plot(mu,tvg,'k',label='TV'); ax[1].plot(mu,np.minimum(np.sqrt(dg/2),1.5),'r--',label=r'$\sqrt{D/2}=\mu/2$'); ax[1].axhline(1,color='0.5',lw=0.8,ls=':')
ax[1].set_ylim(0,1.5); ax[1].set_xlabel(r'mean shift $\mu/\sigma$ of two Gaussians'); ax[1].set_ylabel('total variation'); ax[1].legend(fontsize=7.5,loc='upper left')
fig.tight_layout(); save(fig,'ch02_more2_pinsker')
