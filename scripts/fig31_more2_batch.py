"""ch31 more2: viscous-convective spectrum from the flux model E = chi/(gamma k) exp(-D k^2/gamma)."""
from figstyle import *
from scipy.integrate import solve_ivp
Sc=[1.,10.,100.,1000.]; kk=np.logspace(-3,1.7,600)  # in units of 1/eta
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for s,c,ls in zip(Sc,'krbm',['-','--','-.',':']):
    gam=1.;D=1./s  # units nu=1, gamma=1 -> eta=(nu^3/eps)^(1/4)... gamma=sqrt(eps/nu)=1 gives eta=1
    E=np.exp(-D*kk**2/gam)/(gam*kk)
    m=kk>1
    ax[0].loglog(kk[m],E[m],c+ls,label=r'$\mathrm{Sc}=%g$'%s)
    print(s,'kB eta',np.sqrt(gam/D),'diss captured to k=1.5 kB',1-np.exp(-2.25))
ax[0].set_xlabel(r'$k\eta$');ax[0].set_ylabel(r'$E_\theta(k)\,\gamma/\chi$');ax[0].legend(fontsize=8);ax[0].set_ylim(1e-4,20)
# numerical check: flux ODE dPi/dk=-2 D k Pi/gamma
s=100.;D=1/s;sol=solve_ivp(lambda k,P:-2*D*k*P,[0.1,60],[1.],t_eval=np.logspace(-1,np.log10(60),50),rtol=1e-10)
print('ODE vs analytic max err',np.max(abs(sol.y[0]-np.exp(-D*(sol.t**2-0.01)))))
for s_,c,ls in zip(Sc,'krbm',['-','--','-.',':']):
    kb=np.logspace(-1,2,300);ax[1].semilogx(kb,np.exp(-kb**2/s_),c+ls,label=r'$\mathrm{Sc}=%g$'%s_)
ax[1].set_xlabel(r'$k\eta$');ax[1].set_ylabel(r'scalar-variance flux $\Pi(k)/\chi$');ax[1].legend(fontsize=8);ax[1].set_xlim(0.1,100)
fig.tight_layout();save(fig,'ch31_more2_batch',params=dict(Sc=Sc))
