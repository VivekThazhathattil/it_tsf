from figstyle import *
from scipy.special import gammaln
from scipy.stats import chi
ns=[1,2,10,100,1000]
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
r=np.linspace(0,3.2,800)
for n,c,l in zip(ns,'kbrcm',LS):
    s=np.sqrt(n); ax[0].plot(r,chi.pdf(r*s,n)*s if n<300 else chi.pdf(r*s,n)*s,color=c,ls=l,label=f'$n={n}$')
ax[0].set_xlim(0,2.2);ax[0].set_ylim(0,6);ax[0].set_xlabel(r'$\|Z^n\|/\sqrt{n\sigma^2}$');ax[0].set_ylabel('probability density');ax[0].legend()
nn=np.unique(np.logspace(0,4,60).astype(int))
sd=np.array([np.sqrt(n-2*np.exp(2*(gammaln((n+1)/2)-gammaln(n/2)))) for n in nn])
mu=np.array([np.sqrt(2)*np.exp(gammaln((n+1)/2)-gammaln(n/2)) for n in nn])
ax[1].loglog(nn,sd,'r-',label=r'std$(\|Z^n\|)/\sigma$ (absolute)')
ax[1].loglog(nn,sd/mu,'k--',label=r'std$/$mean (relative)')
ax[1].axhline(1/np.sqrt(2),color='b',ls=':',lw=1);ax[1].text(2000,0.5,r'$1/\sqrt{2}$',color='b',fontsize=9,va='top')
ax[1].set_xlabel('dimension $n$');ax[1].set_ylabel('thickness');ax[1].set_xlim(1,1e4);ax[1].set_ylim(1e-3,2);ax[1].legend(loc='lower left')
fig.subplots_adjust(wspace=0.32);save(fig,'ch06_concentration',params=dict(ns=ns))
fig,ax=plt.subplots(figsize=(5.2,3.2))
c=np.linspace(-1,1,1001)[1:-1]
for n,col,l in zip([3,10,50,200,1000],'kbrcm',LS):
    f=np.exp(gammaln(n/2)-gammaln((n-1)/2))/np.sqrt(np.pi)*(1-c**2)**((n-3)/2)
    ax.plot(c,f/f.max()*(1 if n>3 else 1),color=col,ls=l,label=f'$n={n}$')
ax.set_xlabel(r'$\cos\theta=\langle U,V\rangle/(\|U\|\|V\|)$');ax.set_ylabel('density (normalised to peak 1)');ax.set_xlim(-1,1);ax.set_ylim(0,1.12);ax.legend(loc='upper right',ncol=1)
save(fig,'ch06_angles')
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
n=np.arange(1,41);lv=n/2*np.log(np.pi)-gammaln(n/2+1)
ax[0].plot(n,np.exp(lv),'ro-',ms=3,mfc='r');ax[0].set_xlim(0,40);ax[0].set_xticks(range(0,41,10));ax[0].set_ylim(0,6);ax[0].set_xlabel('dimension $n$');ax[0].set_ylabel('volume of unit ball $V_n$')
nn=np.arange(1,201)
for e,col,l in zip([0.5,0.1,0.01],'kbr',LS):
    ax[1].plot(nn,1-(1-e)**nn,color=col,ls=l,label=rf'$\epsilon={e}$')
ax[1].set_xlim(0,200);ax[1].set_ylim(0,1.0);ax[1].set_xlabel('dimension $n$');ax[1].set_ylabel(r'volume fraction in outer shell');ax[1].legend(loc='center right',bbox_to_anchor=(1,0.3))
fig.subplots_adjust(wspace=0.32);save(fig,'ch06_ballvolume')
fig,ax=plt.subplots(figsize=(5.2,3.2))
nn=np.unique(np.logspace(0,3.5,40).astype(int));lvb=(nn/2*np.log(np.pi*nn)-gammaln(nn/2+1))/np.log(2);lgs=nn/2*np.log2(2*np.pi*np.e)
ax.semilogx(nn,lvb/nn,'r-',label=r'$\frac{1}{n}\log_2\mathrm{Vol}\,B_n(\sqrt{n})$');ax.semilogx(nn,lgs/nn,'k--',label=r'$h(Z)=\frac{1}{2}\log_2(2\pi e)$')
ax.set_xlabel('dimension $n$');ax.set_ylabel('bits per dimension');ax.set_xlim(1,3000);ax.set_ylim(0,2.5);ax.legend(loc='lower right')
save(fig,'ch06_ballentropy')
