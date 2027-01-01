"""ch31 more2: Ri = zeta*phi_h/phi_m^2 for Businger-Dyer forms."""
from figstyle import *
zs=np.linspace(0,5,400); zu=np.linspace(-3,0,300)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
Rs=zs/(1+5*zs); ax[0].plot(zs,Rs,'k-',label=r'stable: $\zeta/(1+5\zeta)$');ax[0].axhline(0.2,color='r',ls='--',label=r'$\mathrm{Ri}\to1/5$')
phm=(1-16*zu)**-0.25;phh=(1-16*zu)**-0.5;ax[0].plot(zu,zu*phh/phm**2,'b-.',label=r'unstable: $\mathrm{Ri}=\zeta$')
ax[0].set_xlabel(r'$\zeta=z/L$');ax[0].set_ylabel(r'$\mathrm{Ri}$');ax[0].legend(fontsize=8,loc='center right');ax[0].axhline(0,color='gray',lw=0.5)
ax[1].plot(zs,1+5*zs,'k-',label=r'$\phi_m=\phi_h=1+5\zeta$ (stable)');ax[1].plot(zu,phm,'r--',label=r'$\phi_m=(1-16\zeta)^{-1/4}$');ax[1].plot(zu,phh,'b-.',label=r'$\phi_h=(1-16\zeta)^{-1/2}$')
ax[1].set_xlabel(r'$\zeta=z/L$');ax[1].set_ylabel(r'$\phi$');ax[1].set_ylim(0,12);ax[1].legend(fontsize=8,loc='upper left')
fig.tight_layout();save(fig,'ch31_more2_riz',params=dict(beta=5,gamma=16))
g,T,dz,dU,dT=9.81,288.,8.,3.,1.
Rib=g*dT*dz/(T*dU**2);print('Rib',Rib,'zeta',Rib/(1-5*Rib))
