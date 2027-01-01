from figstyle import *
from scipy.stats import norm
mu=np.linspace(0.01,4,300)
tv=2*norm.cdf(mu/2)-1; H2=1-np.exp(-mu**2/8); kl=mu**2/2; chi=np.exp(mu**2)-1
for m in (1,2,4): print(m,2*norm.cdf(m/2)-1,1-np.exp(-m*m/8),m*m/2,np.exp(m*m)-1)
s=np.linspace(0.55,3,300)
dPQ=np.log(s)+1/(2*s**2)-0.5   # D(N(0,1)||N(0,s^2))
dQP=-np.log(s)+s**2/2-0.5
chiPQ=s**2/np.sqrt(2*s**2-1)-1
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
ax[0].semilogy(mu,tv,'k',label='TV'); ax[0].semilogy(mu,H2,'r--',label=r'$H^2$ (squared Hellinger)'); ax[0].semilogy(mu,kl,'b-.',label=r'$D$ (nat)'); ax[0].semilogy(mu,chi,'c:',lw=1.8,label=r'$\chi^2$')
ax[0].set_ylim(1e-4,1e3); ax[0].set_xlabel(r'mean shift $\mu/\sigma$'); ax[0].set_ylabel('divergence'); ax[0].legend(fontsize=7.5,loc='lower right')
ax[1].semilogy(s,dPQ,'k',label=r'$D(P\|Q)$'); ax[1].semilogy(s,dQP,'r--',label=r'$D(Q\|P)$'); ax[1].semilogy(s,chiPQ,'b-.',label=r'$\chi^2(P\|Q)$')
ax[1].axvline(1/np.sqrt(2),color='0.5',ls=':',lw=0.8); ax[1].set_xlabel(r'width $s$ of $Q=\mathrm{N}(0,s^2)$ ($P=\mathrm{N}(0,1)$)'); ax[1].set_ylabel('divergence'); ax[1].set_ylim(1e-3,1e2); ax[1].legend(fontsize=7.5,loc='upper center')
fig.tight_layout(); save(fig,'ch02_more2_fdiv')
