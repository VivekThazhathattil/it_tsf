import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rho,mu,R=1000.,1e-3,0.5e-3
Q=1e-7;Ub=Q/(np.pi*R**2);print('Ub',Ub,'ReD',2*R*Ub*rho/mu)
for L in (0.1,0.2): print(L,'visc',8*mu*L*Q/(np.pi*R**4),'KE term rho Ub^2',rho*Ub**2)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
L=np.linspace(0,0.3,50)
for Qv,c,ls in [(1e-7,'k','-'),(2e-7,'r','--')]:
    Ubv=Qv/(np.pi*R**2);ax[0].plot(L*1e3,8*mu*L*Qv/(np.pi*R**4)+rho*Ubv**2,c=c,ls=ls,label=r'$Q=%.0f\times10^{-7}$ m$^3$/s'%(Qv*1e7))
    ax[0].plot(L*1e3,8*mu*L*Qv/(np.pi*R**4),c=c,ls=ls,lw=0.6)
ax[0].set_xlabel('capillary length $L$ (mm)');ax[0].set_ylabel(r'$\Delta p$ (Pa)');ax[0].legend()
Re=np.linspace(0,1500,100)
for LR,c,ls in [(100,'k','-'),(200,'r','--'),(400,'b','-.')]: ax[1].plot(Re,100*Re/(16*LR),c=c,ls=ls,label='$L/R=%d$'%LR)
ax[1].set_xlabel(r'$\mathrm{Re}_D=2RU_b/\nu$');ax[1].set_ylabel(r'error in $\mu$ (\%)');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch24_more4_capillary',params=dict(R=R,mu=mu))
