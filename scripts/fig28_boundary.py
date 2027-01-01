"""Crocco-Busemann profiles and van Driest transform; ch28."""
import numpy as np, figstyle as fs
from figstyle import plt, LS
g=1.4;r=0.89
fig,ax=plt.subplots(1,3,figsize=(9.2,3.1))
for Me,c,ls in zip([0,2,5,8],'krbm',LS):
    u=np.linspace(0,1,200)
    # adiabatic wall: T/Te = 1 + r(g-1)/2 Me^2 (1-(u)^2) ; Tw=Tr
    T=1+r*(g-1)/2*Me**2*(1-u**2);rho=1/T
    ax[0].plot(u,T,c=c,ls=ls,label=r'$\mathrm{Ma}_e=%g$'%Me);ax[1].plot(u,rho,c=c,ls=ls)
    Tw=T[0]
    # van Driest: dUvd = sqrt(rho/rho_w) dU = sqrt(Tw/T) dU
    uvd=np.concatenate([[0],np.cumsum(0.5*(np.sqrt(Tw/T[1:])+np.sqrt(Tw/T[:-1]))*np.diff(u))])
    ax[2].plot(u,uvd,c=c,ls=ls)
ax[0].set_xlabel(r'$U/U_e$');ax[0].set_ylabel(r'$T/T_e$');ax[0].legend(fontsize=7)
ax[1].set_xlabel(r'$U/U_e$');ax[1].set_ylabel(r'$\rho/\rho_e$')
ax[2].set_xlabel(r'$U/U_e$');ax[2].set_ylabel(r'$U_{\rm vD}/U_e$')
fig.tight_layout();fs.save(fig,'ch28_crocco',params=dict(gamma=g,recovery=r))
for Me in [2,5,8]: 
    T=1+r*(g-1)/2*Me**2; print(Me,'Tw/Te',T,'rho_w/rho_e',1/T)
