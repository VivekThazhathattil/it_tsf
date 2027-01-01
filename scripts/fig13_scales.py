from figstyle import *
from figmodel import *
cols=list(C.values());Rls=[40,100,250,600,1500]
fig,ax=plt.subplots(1,3,figsize=(7.6,2.8))
for i,Rl in enumerate(Rls):
    ReL=3*Rl**2/20;kap,E,nu,eta=model(ReL);k=tz(E,kap);eps=2*nu*tz(kap**2*E,kap);L=k**1.5/eps
    ax[0].loglog(kap*eta,E/(eps*nu**5)**.25,color=cols[i%6],ls=LS[i%6],label=r'$\Re_\lambda=%d$'%Rl)
    ax[1].loglog(kap*L,E/(k*L),color=cols[i%6],ls=LS[i%6])
    ax[2].semilogx(kap*eta,E*kap**(5/3)/eps**(2/3),color=cols[i%6],ls=LS[i%6])
x=np.array([1e-3,0.1]);ax[0].loglog(x,1.5*x**(-5/3),'k:',lw=1);ax[0].text(3e-3,5e3,r'$-5/3$',fontsize=8)
ax[0].set_xlabel(r'$\kappa\eta$');ax[0].set_ylabel(r'$E/(\varepsilon\nu^5)^{1/4}$');ax[0].set_xlim(1e-3,3);ax[0].set_ylim(1e-6,1e7);ax[0].legend(fontsize=6,loc='lower left')
ax[1].set_xlabel(r'$\kappa L$');ax[1].set_ylabel(r'$E/(kL)$');ax[1].set_xlim(0.1,1e4);ax[1].set_ylim(1e-9,10)
ax[2].set_xlabel(r'$\kappa\eta$');ax[2].set_ylabel(r'$\varepsilon^{-2/3}\kappa^{5/3}E$');ax[2].set_xlim(1e-3,3);ax[2].set_ylim(0,1.8);ax[2].axhline(1.5,color='k',ls=':',lw=0.8)
fig.tight_layout();save(fig,'ch13_spectrum_scaling',params=dict(model='Pope (2000) model spectrum, C=1.5,cL=6.78,beta=5.2,ceta=0.40',Re_lambda=Rls))
# energy and dissipation spectra
Rl=250;ReL=3*Rl**2/20;kap,E,nu,eta=model(ReL);k=tz(E,kap);eps=2*nu*tz(kap**2*E,kap);L=k**1.5/eps
fig,ax=plt.subplots(1,2,figsize=(6.8,2.8))
ax[0].loglog(kap*eta,E/(eps*nu**5)**.25,'k-',label=r'$E$');ax[0].loglog(kap*eta,2*nu*kap**2*E/(eps*nu**5)**.25,'r--',label=r'$D=2\nu\kappa^2E$')
ax[0].set_xlabel(r'$\kappa\eta$');ax[0].set_ylabel(r'$E,\ D$ (units of $(\varepsilon\nu^5)^{1/4}$)');ax[0].set_xlim(1e-3,3);ax[0].set_ylim(1e-3,1e7);ax[0].legend(fontsize=8)
ax[1].semilogx(kap*eta,kap*E/k,'k-',label=r'$\kappa E/k$');ax[1].semilogx(kap*eta,kap*2*nu*kap**2*E/eps,'r--',label=r'$\kappa D/\varepsilon$')
ax[1].set_xlabel(r'$\kappa\eta$');ax[1].set_ylabel('area-preserving form');ax[1].set_xlim(1e-3,3);ax[1].set_ylim(0,0.8);ax[1].legend(fontsize=8,loc='upper left')
fig.tight_layout();save(fig,'ch13_spectrum_dissipation',params=dict(Re_lambda=Rl,model='Pope model spectrum'))
print('k,eps,L',k,eps,L,'kappa_peak_D*eta',kap[np.argmax(kap*2*nu*kap**2*E)]*eta,'kmax_E*L',kap[np.argmax(kap*E)]*L)
# scale ratios vs Re_L
ReL=np.logspace(2,8,50)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
ax[0].loglog(ReL,ReL**-.75,'k-',label=r'$\eta/L$');ax[0].loglog(ReL,np.sqrt(10)*ReL**-.5,'r--',label=r'$\lambda_g/L$');ax[0].loglog(ReL,ReL**-.5,'b-.',label=r'$\tau_\eta/\tau_0$');ax[0].loglog(ReL,ReL**-.25,'c:',label=r'$u_\eta/u_0$')
ax[0].set_xlabel(r'$\Re_L=k^2/(\varepsilon\nu)$');ax[0].set_ylabel('scale ratio');ax[0].legend(fontsize=8);ax[0].set_xlim(1e2,1e8)
for i,R in enumerate([1e3,1e5,1e7]):
    l=np.logspace(0,-0.75*np.log10(R),100);ax[1].loglog(l,l**(1/3)*1.0,color=cols[i],ls=LS[i],alpha=0)
    lm=l[l>=R**-.75];ax[1].loglog(lm,lm**(1/3),color=cols[i],ls=LS[i],label=r'$\Re_0=10^{%d}$'%np.log10(R));ax[1].plot(R**-.75,R**-.25,'o',color=cols[i],ms=4)
ax[1].set_xlabel(r'$\ell/\ell_0$');ax[1].set_ylabel(r'$u(\ell)/u_0$');ax[1].legend(fontsize=8,loc='lower right');ax[1].set_xlim(1e-6,1);ax[1].set_ylim(1e-2,1.2)
fig.tight_layout();save(fig,'ch13_scale_ratios',params=dict(note='circles mark Kolmogorov scale (eta,u_eta)'))
