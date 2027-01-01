"""Lilly's derivation of the Smagorinsky constant from the Kolmogorov spectrum and the model flux against filter width (Pao spectrum, C=1.5)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
C=1.5; Cs_L=(1/np.pi)*(1.5*C)**-0.75
def S2(kc,eps,eta):  # <|S|^2> = 2 int_0^kc k^2 E dk for the Pao spectrum (closed form)
    a=1.5*C*eta**(4/3); return 2*C*eps**(2/3)*3/(4*a)*(1-np.exp(-a*kc**(4/3)))
if __name__=='__main__':
    print('Cs Lilly',Cs_L)
    nu=1.5e-5; eps=1e-3; eta=(nu**3/eps)**.25; D=10.; kc=np.pi/D; S=np.sqrt(S2(kc,eps,eta)); nut=(Cs_L*D)**2*S
    print('eta',eta,'D/eta',D/eta,'|S|',S,'nut',nut,'nut/nu',nut/nu,'flux',nut*S**2,'L/eta for L=100',100/eta,'N_DNS',(100/eta)**3,'N_LES',(100/D)**3)
    r=np.logspace(0,4.5,300); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
    for cs,ls,c in ((0.10,'--','r'),(Cs_L,'-','k'),(0.22,'-.','b')):
        Dl=r*eta; fl=(cs*Dl)**2*S2(np.pi/Dl,eps,eta)**1.5/eps; ax[0].semilogx(r,fl,c+ls,label=r'$C_s=%.3f$'%cs)
    ax[0].axhline(1,color='grey',lw=.6); ax[0].set_xlabel(r'filter width $\Delta/\eta$'); ax[0].set_ylabel(r'modelled flux $\Pi_{\rm model}/\varepsilon$'); ax[0].legend(); ax[0].set_ylim(0,1.6)
    Dl=np.logspace(-3,2,100); ax[1].loglog(Dl,[(Cs_L*d)**2*np.sqrt(S2(np.pi/d,eps,eta)) for d in Dl],'k-',label=r'$\nu_t$ (Lilly $C_s$)'); ax[1].axhline(nu,color='r',ls='--',label=r'molecular $\nu$')
    ax[1].set_xlabel(r'filter width $\Delta$ (m)'); ax[1].set_ylabel(r'$\nu_t$ (m$^2$/s)'); ax[1].legend(fontsize=8)
    fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch29_more3_lilly',params=dict(C=C,eps=eps,nu=nu))
    for d in (1e-3,1e-2,0.1,1,10): print(d,(Cs_L*d)**2*np.sqrt(S2(np.pi/d,eps,eta)),(Cs_L*d)**2*S2(np.pi/d,eps,eta)**1.5/eps)
