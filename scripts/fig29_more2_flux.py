"""Spectral energy budget of stationary isotropic turbulence with the Pope model spectrum: flux, dissipation and compensated spectrum."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import cumulative_trapezoid as ct
from pope2 import E_pope
eps=1.;nu=1.;eta=1.;L=300.
k=np.logspace(-4,0.3,6000); E=E_pope(k,eps,nu,L)
K=np.trapezoid(E,k); up=np.sqrt(2*K/3); lam=np.sqrt(15*nu*up**2/eps); Rel=up*lam/nu
D=2*nu*ct(k**2*E,k,initial=0); Pi=eps-D; Pi2=ct(0*k,k,initial=0)
print('K',K,'u',up,'lam',lam,'Re_lam',Rel,'total dissipation/eps',D[-1],'L11-type L/eta',L)
dk=2*nu*k**2*E; cE=ct(E,k,initial=0)/K
for kk in (0.01,0.03,0.1,0.2,0.5): i=np.searchsorted(k,kk); print('k eta',kk,'Pi/eps',Pi[i],'cum energy frac',cE[i],'cum diss frac',D[i]/D[-1])
kp=k[np.argmax(k**2*E)]; print('peak of k^2E at k*eta=',kp,' 50% diss at',k[np.searchsorted(D/D[-1],0.5)],' 90% energy below k*eta=',k[np.searchsorted(cE,0.9)],'; k L at 90% energy',k[np.searchsorted(cE,0.9)]*L)
fig,ax=plt.subplots(1,2,figsize=(8.8,3.5))
ax[0].loglog(k*eta,E/(eps**(2/3)*k**(-5/3)),'k-',label=r'$E/(\varepsilon^{2/3}k^{-5/3})$'); ax[0].axhline(1.5,color='r',ls='--',lw=0.9,label='$C=1.5$')
ax[0].set_xlabel(r'$k\eta$'); ax[0].set_ylabel('compensated spectrum'); ax[0].legend(fontsize=8,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2); ax[0].set_ylim(1e-3,3)
ax[1].semilogx(k*eta,Pi/eps,'k-',label=r'flux $\Pi(k)/\varepsilon$'); ax[1].semilogx(k*eta,D/eps,'r--',label=r'cumulative dissipation $D(k)/\varepsilon$')
ax[1].semilogx(k*eta,k*dk/eps,'b-.',label=r'$2\nu k^3E/\varepsilon$ (dissipation per $\ln k$)'); ax[1].semilogx(k*eta,cE,'c:',label='cumulative energy fraction')
ax[1].set_xlabel(r'$k\eta$'); ax[1].set_ylim(-0.05,1.25); ax[1].legend(fontsize=7,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2); ax[1].set_xlim(1e-3,2)
fig.subplots_adjust(wspace=0.28); fs.save(fig,'ch29_more2_flux',params=dict(L_over_eta=L,Cpope=1.5))
