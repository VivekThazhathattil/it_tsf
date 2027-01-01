from figstyle import *
from scipy.special import ive
def burgers(x,t,nu,nmax=400):
    # Cole-Hopf for u0=sin x: phi0=exp(cos x/(2nu)) => phi=sum a_n exp(-nu n^2 t) cos nx, a_n propto I_n(1/(2nu)), u=-2nu phi_x/phi
    n=np.arange(0,nmax); a=ive(n,1/(2*nu)); a[1:]*=2
    ph=(a[:,None]*np.exp(-nu*n[:,None]**2*t)*np.cos(n[:,None]*x[None])).sum(0)
    phx=(-a[:,None]*n[:,None]*np.exp(-nu*n[:,None]**2*t)*np.sin(n[:,None]*x[None])).sum(0)
    return -2*nu*phx/ph
x=np.linspace(0,2*np.pi,1201)
u0=burgers(x,0,0.05); print('check t=0',np.abs(u0-np.sin(x)).max())  # u=-2nu phi_x/phi, phi0 ~ exp(cos x/2nu): u0=sin x
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9)); nu=0.04
for t,ls,c in zip([0,0.5,1,1.5,2.5],LS,'krbcm'): ax[0].plot(x,burgers(x,t,nu),color=c,ls=ls,label=rf'$t={t}$')
ax[0].set_xlabel(r'$x$'); ax[0].set_ylabel(r'$u$'); ax[0].legend(fontsize=8,ncol=2,loc='upper right'); ax[0].set_ylim(-1.1,1.6)
tt=np.linspace(0.02,3,150); xf=np.linspace(0.0001,2*np.pi,6001)
for nu_,ls,c in zip([0.2,0.08,0.04],LS,'rbg'):
    sl=[np.gradient(burgers(xf,t,nu_),xf).min() for t in tt]; ax[1].semilogy(tt,-np.array(sl),color=c,ls=ls,label=rf'$\nu={nu_}$')
    print(nu_,'max steepness',max(-np.array(sl)),'at t=',tt[int(np.argmax(-np.array(sl)))])
ax[1].semilogy(tt,np.where(tt<1,1/(1-tt),np.nan),'k:',label=r'inviscid $1/(1-t)$'); ax[1].set_ylim(0.3,60)
ax[1].set_xlabel(r'$t$'); ax[1].set_ylabel(r'steepest negative slope $-\min\,\partial_xu$'); ax[1].legend(fontsize=8,loc='upper right')
fig.tight_layout(); save(fig,'ch24_more_burgers',source_data=['Cole-Hopf exact series'],params=dict(nu_left=nu))
