"""ch28 rotating-flow figures: Ekman spiral, scale-dependent Rossby number."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
zeta=np.linspace(0,6,400);u=1-np.exp(-zeta)*np.cos(zeta);v=np.exp(-zeta)*np.sin(zeta)
fig,ax=plt.subplots(1,2,figsize=(7.6,3.3))
ax[0].plot(zeta,u,'k-',label=r'$u/U_g$ (along geostrophic flow)');ax[0].plot(zeta,v,'r--',label=r'$v/U_g$ (cross-isobar)')
ax[0].axhline(1,color='gray',lw=.6);ax[0].set_xlabel(r'$z/\delta_E$');ax[0].set_ylabel('velocity / $U_g$');ax[0].legend(fontsize=7,loc='center right')
ax[1].plot(u,v,'b-');ax[1].plot([1],[0],'ko',ms=3);ax[1].plot([0],[0],'ko',ms=3)
for z0 in [0.5,1,np.pi/2,np.pi,2*np.pi]:
    i=np.argmin(abs(zeta-z0));ax[1].plot(u[i],v[i],'ro',ms=3);ax[1].text(u[i]+0.03,v[i]+0.03,r'$%.2g$'%z0,fontsize=7)
ax[1].set_xlabel(r'$u/U_g$');ax[1].set_ylabel(r'$v/U_g$');ax[1].set_aspect('equal')
fig.tight_layout();fs.save(fig,'ch28_ekman')
i=np.argmax(v);print('max cross at zeta',zeta[i],v[i],'angle at wall',np.degrees(np.arctan2(1,1)))  # near wall u~v -> 45 deg
# Rossby vs scale
l=np.logspace(-4,2,300)
fig,ax=plt.subplots(figsize=(5.2,3.4))
for eps,Om,lab,c,ls in [(1e-4,1.0,r'tank: $\varepsilon=10^{-4}$ W/kg, $\Omega=1$ rad/s','k','-'),(1e-6,7.3e-5,r'ocean: $\varepsilon=10^{-6}$ W/kg, $f/2=7.3\times10^{-5}$','r','--'),(1e-2,7.3e-5,r'atmosph.\ BL: $\varepsilon=10^{-2}$ W/kg, $f/2=7.3\times10^{-5}$','b','-.')]:
    Ro=eps**(1/3)*l**(-2/3)/(2*Om);ax.loglog(l,Ro,c=c,ls=ls,label=lab)
    lz=(eps/(2*Om)**3)**0.5;ax.plot([lz],[1],c+'o',ms=4);print(lab,'l_Omega',lz)
ax.axhline(1,color='gray',lw=.6);ax.set_xlabel(r'scale $\ell$ (m)');ax.set_ylabel(r'$\mathrm{Ro}_\ell=\varepsilon^{1/3}\ell^{-2/3}/(2\Omega)$');ax.legend(fontsize=6,loc='upper right');ax.set_ylim(1e-3,1e5)
fs.save(fig,'ch28_rossby')
