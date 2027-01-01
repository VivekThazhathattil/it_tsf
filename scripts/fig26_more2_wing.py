import numpy as np, matplotlib.pyplot as plt, figstyle
U=60.;nu=1.46e-5;c=1.5;rho=1.225;Retr=5e5;xt=Retr*nu/U
x=np.linspace(1e-3,c,1500); Rx=U*x/nu
# laminar Blasius up to xt; turbulent from xt: matching momentum thickness (theta continuous), then turbulent 1/5 law
th_lam=0.664*x/np.sqrt(Rx); th_t=th_lam[np.searchsorted(x,xt)]
# turbulent theta' = Cf/2 with Cf=0.0577 Rx^-1/5 ; use delta ~ 0.37 x Rx^-1/5 from virtual origin: here use momentum integral theta^(5/4) growth
# Cf=0.0256 Re_theta^-1/4 (approx) -> theta^{1/4} dtheta = 0.0128 (nu/U)^{1/4} dx
th=np.where(x<xt,th_lam,0.)
k=0.0128*(nu/U)**0.25
tht=((th_t**1.25)+1.25*k*np.maximum(x-xt,0))**0.8
th=np.where(x<xt,th_lam,tht)
Cf=np.where(x<xt,0.664/np.sqrt(Rx),0.0256*(U*th/nu)**-0.25*2)  # placeholder, fixed below
Cf=np.where(x<xt,0.664/np.sqrt(Rx),2*0.0128*(U*th/nu)**-0.25)  # Cf = 2 dtheta/dx = 2k theta^-1/4 ... equivalent
delta=np.where(x<xt,4.91*x/np.sqrt(Rx),0.37*x*Rx**-0.2)
CD_mixed=0.074*(U*c/nu)**-0.2-1742/(U*c/nu); CD_turb=0.074*(U*c/nu)**-0.2
print('xt',xt,'Re_c',U*c/nu,'delta at xt mm',4.91*xt/np.sqrt(Retr)*1e3,'delta TE turb mm',0.37*c*(U*c/nu)**-0.2*1e3,'CD mixed',CD_mixed,'CD turb',CD_turb,'ratio',CD_turb/CD_mixed)
Swet=32.; D=0.5*rho*U**2*Swet*CD_mixed; print('friction drag N',D)
fig,ax=plt.subplots(1,2,figsize=(7.2,3.2))
ax[0].plot(x,th*1e3,'k-',label='laminar then turbulent'); ax[0].plot(x,th_lam*1e3,'r--',label='laminar continued'); ax[0].plot(x,0.036*x*Rx**-0.2*1e3,'b-.',label='turbulent from $x=0$')
ax[0].axvline(xt,color='b',ls=':'); ax[0].set_xlabel('distance from leading edge $x$ (m)'); ax[0].set_ylabel('momentum thickness $\\theta$ (mm)'); ax[0].legend(loc='upper left',fontsize=8)
ax[1].semilogy(x,Cf,'k-',label='mixed layer'); ax[1].semilogy(x,0.664/np.sqrt(Rx),'r--',label='laminar continued'); ax[1].semilogy(x,0.0576*Rx**-0.2,'b-.',label='fully turbulent from $x=0$')
ax[1].axvline(xt,color='b',ls=':'); ax[1].set_xlabel('$x$ (m)'); ax[1].set_ylabel('local skin friction $C_f$'); ax[1].legend(fontsize=7,loc='center right'); ax[1].set_ylim(1e-3,1e-1)
fig.subplots_adjust(wspace=0.35); figstyle.save(fig,'ch26_more2_wing')
print('Cf just before/after',Cf[np.searchsorted(x,xt)-2],Cf[np.searchsorted(x,xt)+2])

print('theta TE mixed mm',th[-1]*1e3,'lam',th_lam[-1]*1e3,'turb',0.036*c*(U*c/nu)**-0.2*1e3)
