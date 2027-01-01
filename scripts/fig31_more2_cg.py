"""ch31 more2: counter-gradient heat flux from the local-equilibrium flux equation <w th> = -K (dTh/dz - gamma_c)."""
from figstyle import *
g=9.81;T0=300.;w2=0.5;th2=0.04;tau=100.
gam=g/T0*th2/w2;K=tau*w2; print('gamma_c K/km',gam*1e3,'K',K,'flux at zero gradient',K*gam)
G=np.linspace(-6e-3,8e-3,300)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(G*1e3,-K*G,'k-',label=r'gradient diffusion, $\gamma_c=0$');ax[0].plot(G*1e3,-K*(G-gam),'r--',label=r'with $\gamma_c=%.1f$ K/km'%(gam*1e3))
ax[0].axhline(0,color='gray',lw=0.6);ax[0].axvline(0,color='gray',lw=0.6);ax[0].axvspan(0,gam*1e3,color='0.9')
ax[0].set_xlabel(r'$\mathrm{d}\Theta/\mathrm{d}z$ (K/km)');ax[0].set_ylabel(r"$\overline{w'\theta'}$ (K m/s)");ax[0].legend(fontsize=8,loc='upper right')
Gs=G[abs(G)>3e-4];ax[1].plot(Gs*1e3,-(-K*(Gs-gam))/Gs*0+(K*(Gs-gam))/Gs,'r--',label='apparent');ax[1].axhline(K,color='k',lw=1.4,label=r'$K=\tau\overline{w^2}$')
ax[1].axhline(0,color='gray',lw=0.6);ax[1].set_ylim(-150,300);ax[1].set_xlabel(r'$\mathrm{d}\Theta/\mathrm{d}z$ (K/km)');ax[1].set_ylabel(r'apparent diffusivity $K_{\rm app}$ (m$^2$/s)');ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch31_more2_cg',params=dict(w2=w2,th2=th2,tau=tau,T0=T0))
