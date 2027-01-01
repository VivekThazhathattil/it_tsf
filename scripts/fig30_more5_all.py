"""Round-5 figures for ch30: (a) drag reduction at constant flow rate / pressure gradient / power, (b) turbulent Couette vs Poiseuille mean flow (mixing length)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sys
from scipy.optimize import brentq
kap=0.41; C=20.3-np.log(1000)/kap   # model U_b^+ = ln(Re_tau)/kappa + C + dU, reproduces 20.3 at Re_tau=1000
Ub=lambda Rt,dU=0.: np.log(Rt)/kap+C+dU
def fig_dr():
    Rb0=[2e4,2e5,2e6]; dUs=np.linspace(0,6,61); cols='kbr'; ls=['-','--','-.']
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4))
    for Rb,c,l in zip(Rb0,cols,ls):
        Rt0=brentq(lambda R:2*R*Ub(R)-Rb,10,1e6); u0=Ub(Rt0); dr_cfr=[];dr_cpg=[]
        for dU in dUs:
            Rt=brentq(lambda R:2*R*Ub(R,dU)-Rb,5,1e6); dr_cfr.append(1-(u0/Ub(Rt,dU))**2); dr_cpg.append(1-(u0/(u0+dU))**2)
        ax[0].plot(dUs,100*np.array(dr_cfr),color=c,ls=l,label=r'$Re_b=%s$'%{2e4:r'2\times10^4',2e5:r'2\times10^5',2e6:r'2\times10^6'}[Rb]); ax[0].plot(dUs,100*np.array(dr_cpg),color=c,ls=l,lw=0.7,alpha=0.6)
        print('Re_b=%.0e: Re_tau0=%.0f U_b0+=%.2f; dU=2: DR_CFR=%.1f%% DR_CPG(def 1-(U0/(U0+dU))^2)=%.1f%%'%(Rb,Rt0,u0,100*dr_cfr[20],100*dr_cpg[20]))
    # three constraints at Re_tau0 = 1000, dU=2
    Rt0=1000.; u0=Ub(Rt0); dU=2.
    # CPG: u_tau fixed -> U_b'/U_b = (u0+dU)/u0 ; wall drag unchanged
    g_cpg=(u0+dU)/u0
    # CPP: u_tau^2*U_b fixed (pumping power per wall area = tau_w*U_b): U_b'=U_b*(u_tau/u_tau')^2 ... solve for u_tau ratio q=u_tau'/u_tau: q^2*q*(Ub+ at Re_tau q)=u0 => q^3*Ub(Rt0 q,dU)=u0
    q=brentq(lambda q:q**3*Ub(Rt0*q,dU)-u0,0.5,1.2); g_cpp=q*Ub(Rt0*q,dU)/u0
    # CFR: Re_b fixed
    Rb=2*Rt0*u0; Rt=brentq(lambda R:2*R*Ub(R,dU)-Rb,5,1e6); q2=Rt/Rt0
    print('Re_tau0=1000 dU=2: CPG: flow rate x%.3f, wall stress x1; CPP: u_tau x%.3f flow rate x%.3f, wall stress x%.3f; CFR: u_tau x%.3f, wall stress x%.3f (DR=%.1f%%), power saving %.1f%%'%(g_cpg,q,g_cpp,q*q,q2,q2*q2,100*(1-q2*q2),100*(1-q2**3)))
    ax[0].set_xlabel(r'log-law shift $\Delta U^+$'); ax[0].set_ylabel(r'$DR$ (\%)'); ax[0].legend(fontsize=7.5,loc='upper left'); ax[0].text(.85,.1,'(a)',transform=ax[0].transAxes)
    Rts=np.logspace(2,5,40)
    for dU,c,l in ((1,'k','-'),(2,'r','--'),(4,'b','-.')):
        ax[1].semilogx(Rts,100*(1-(Ub(Rts)/(Ub(Rts)+dU))**2),color=c,ls=l,label=r'$\Delta U^+=%d$'%dU)
    ax[1].set_xlabel(r'$Re_\tau$ of the uncontrolled flow'); ax[1].set_ylabel(r'$DR$ at constant $\tau_w$ (\%)'); ax[1].legend(fontsize=8); ax[1].text(.05,.1,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch30_more5_dr',params=dict(kappa=kap,C=C))
def profile(Rt,couette,lam=0.09,A=26.):
    y=np.concatenate([np.linspace(0,1,2001)[1:],np.logspace(0,np.log10(Rt),4000)]); y=np.unique(y)
    D=1-np.exp(-y/A); l=np.minimum(kap*y*D,lam*Rt); T=np.ones_like(y) if couette else 1-y/Rt
    S=np.where(l>0,(-1+np.sqrt(1+4*l**2*T))/(2*l**2),T); U=np.concatenate([[0],np.cumsum(0.5*(S[1:]+S[:-1])*np.diff(y))])
    nu=l**2*S; return y,S,U,nu,T
def fig_couette():
    fig,ax=plt.subplots(1,2,figsize=(9.2,3.4))
    for Rt in (500,1000,2000,5000):
        yP,SP,UP,nP,TP=profile(Rt,False); yC,SC,UC,nC,TC=profile(Rt,True); i=-1
        print('Re_tau=%d: Poiseuille U_c+=%.2f (centreline), Couette U_w+=%.2f (half-gap), log-law kappa^-1 ln Re_tau+B(5.0)=%.2f; nu_t/nu at y=h: P %.1f C %.1f ; dU+/dy+ at y=h: P %.4f C %.4f'%(Rt,UP[-1],UC[-1],np.log(Rt)/kap+5.0,nP[-1],nC[-1],SP[-1],SC[-1]))
    Rt=1000; yP,SP,UP,nP,TP=profile(Rt,False); yC,SC,UC,nC,TC=profile(Rt,True)
    ax[0].semilogx(yP,UP,'k-',label='Poiseuille (channel)'); ax[0].semilogx(yC,UC,'r--',label='Couette'); yy=yP[yP>30]; ax[0].semilogx(yy,np.log(yy)/kap+5.0,'b:',label=r'$\kappa^{-1}\ln y^++5.0$')
    ax[0].set_xlim(1,1e3); ax[0].set_ylim(0,28); ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$U^+$'); ax[0].legend(fontsize=8,loc='upper left'); ax[0].text(.88,.1,'(a)',transform=ax[0].transAxes)
    ax[1].semilogx(yP/Rt,SP*yP,'k-',label='Poiseuille'); ax[1].semilogx(yC/Rt,SC*yC,'r--',label='Couette'); ax[1].axhline(1/kap,color='b',ls=':',label=r'$1/\kappa$'); ax[1].set_xlim(1e-2,1)
    ax[1].set_xlabel(r'$y/h$'); ax[1].set_ylabel(r'$y^+\,\mathrm{d}U^+/\mathrm{d}y^+$'); ax[1].legend(fontsize=8,loc='upper left'); ax[1].set_ylim(0,6); ax[1].text(.88,.1,'(b)',transform=ax[1].transAxes)
    i1=np.argmin(abs(yP/Rt-0.5)); print('Re_tau=1000 at y/h=0.5: Xi Poiseuille %.2f Couette %.2f ; at y/h=1: P %.2f C %.2f'%(SP[i1]*yP[i1],SC[i1]*yC[i1],SP[-1]*yP[-1],SC[-1]*yC[-1]))
    fig.tight_layout(); fs.save(fig,'ch30_more5_couette',params=dict(kappa=kap,A=26,lam=0.09,Re_tau=1000))
if __name__=='__main__':
    for a in sys.argv[1:]: {'dr':fig_dr,'couette':fig_couette}[a]()
