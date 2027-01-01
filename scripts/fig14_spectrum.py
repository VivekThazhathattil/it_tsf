from figstyle import *
from scipy.integrate import cumulative_trapezoid as ct
def pope(kap,L,eta,C=1.5,cL=6.78,ce=0.40,beta=5.2,p0=2.0):
    fL=(kap*L/np.sqrt((kap*L)**2+cL))**(5/3+p0);fe=np.exp(-beta*(((kap*eta)**4+ce**4)**0.25-ce))
    return C*kap**(-5/3)*fL*fe   # eps=1
def spectrum(ReL):
    L=1.0;eta=L*ReL**-0.75
    k=np.logspace(-2,np.log10(3/eta),4000);E=pope(k,L,eta);return k,E,L,eta
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
k,E,L,eta=spectrum(1e5);kc=60.0
ax[0].loglog(k,E,'k-')
ax[0].fill_between(k[k<=kc],E[k<=kc],1e-12,color='r',alpha=0.15);ax[0].fill_between(k[k>=kc],E[k>=kc],1e-12,color='b',alpha=0.12)
ax[0].axvline(kc,color='gray',ls=':');ax[0].set_ylim(1e-9,1e3)
ax[0].text(0.03,3e-8,'resolved',color='r',fontsize=9);ax[0].text(90,3e-8,'modelled\n(SGS)',color='b',fontsize=9);ax[0].text(kc*0.55,2.5e1,r'$\kappa_c$',color='gray')
kk=np.array([8,150]);ax[0].loglog(kk,3*kk**(-5/3),'k:',lw=0.8);ax[0].text(12,0.8,r'$\kappa^{-5/3}$')
ax[0].set_xlabel(r'$\kappa L$');ax[0].set_ylabel(r'$E(\kappa)/(\varepsilon^{2/3}L^{5/3})$')
ax[0].set_xlim(1e-2,1e3)
for ReL,ls,c in [(1e4,'-','r'),(1e5,'--','b'),(1e6,'-.','k')]:
    k,E,L,eta=spectrum(ReL)
    # total TKE: integrate to large k
    kf=np.logspace(-3,np.log10(10/eta),20000);Ef=pope(kf,L,eta);cum=ct(Ef,kf,initial=0);tot=cum[-1]
    kc_=np.logspace(0,3.5,200);frac=np.interp(kc_,kf,cum)/tot
    ax[1].semilogx(kc_,frac,color=c,ls=ls,label=r'$Re_L=10^{%d}$'%np.log10(ReL))
    i=np.argmax(frac>=0.8);print(ReL,'80 pct resolved at kcL=%.1f'%kc_[i],'eta',eta)
ax[1].axhline(0.8,color='gray',lw=0.8,ls=':');ax[1].set_xlabel(r'$\kappa_c L$');ax[1].set_ylabel(r'resolved fraction of $k$');ax[1].set_ylim(0,1.0);ax[1].set_xlim(1,3000);ax[1].legend(loc='lower right')
fig.tight_layout();save(fig,'ch14_cutoff',params=dict(model='Pope(2000) eq. 6.246-6.247 spectrum',cL=6.78,beta=5.2,ce=0.4,kcL=kc))
