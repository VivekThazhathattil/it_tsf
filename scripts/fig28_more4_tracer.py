"""Tracer particles through a normal shock (M1=2, gamma=1.4, air): velocity relaxation, Stokes drag vs Schiller-Naumann correction."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import solve_ivp
g=1.4; R=287.; T1=288.; p1=101325.; M1=2.; rho_p=900.; mu=1.8e-5
a1=np.sqrt(g*R*T1); u1=M1*a1; rho1=p1/(R*T1); r=(g+1)*M1**2/((g-1)*M1**2+2); u2=u1/r; rho2=rho1*r; D=u1-u2
def relax(d,corr=True,frac=0.05):
    tau=rho_p*d**2/(18*mu)
    def f(t,s):
        x,v=s; Re=rho2*abs(v-u2)*d/mu; fc=1+0.15*Re**0.687 if corr else 1.
        return [v,-(v-u2)*fc/tau]
    ev=lambda t,s: (s[1]-u2)-frac*D; ev.terminal=True
    sol=solve_ivp(f,[0,2e3*tau],[0,u1],events=ev,rtol=1e-9,atol=1e-9,dense_output=True,max_step=tau/20)
    return sol,tau
if __name__=='__main__':
    print('a1',a1,'u1',u1,'rho1',rho1,'ratio',r,'u2',u2,'rho2',rho2,'Delta u',D)
    ds=np.logspace(-7,-5,13); xs=np.array([[relax(d,c)[0].y[0,-1] for d in ds] for c in (False,True)])
    for d,a,b in zip(ds,*xs): print('d um',d*1e6,'tau us',rho_p*d**2/(18*mu)*1e6,'x95 Stokes mm',a*1e3,'x95 corrected mm',b*1e3)
    d=1e-6; Re0=rho2*D*d/mu; print('Re_p at entry for 1 um',Re0,'correction factor',1+0.15*Re0**0.687)
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    for d,c in zip((0.3e-6,1e-6),'kr'):
        for corr,ls in ((False,'-'),(True,'--')):
            s,tau=relax(d,corr); t=np.linspace(0,s.t[-1],400); X=s.sol(t); ax[0].plot(X[0]*1e3,(X[1]-u2)/D,c+ls,label=(r'$d=%.1f\,\mu$m'%(d*1e6) if not corr else None))
    ax[0].set_xlabel(r'distance behind the shock $x$ (mm)'); ax[0].set_ylabel(r'$(v-u_2)/(u_1-u_2)$'); ax[0].set_xlim(0,2.0); ax[0].legend(loc='upper right')
    ax[0].text(.5,.12,'solid: Stokes drag\ndashed: Schiller--Naumann',transform=ax[0].transAxes,fontsize=8)
    ax[1].loglog(ds*1e6,xs[0]*1e3,'k-',label='Stokes drag'); ax[1].loglog(ds*1e6,xs[1]*1e3,'r--',label='Schiller--Naumann correction')
    ax[1].set_xlabel(r'particle diameter $d$ ($\mu$m)'); ax[1].set_ylabel(r'distance $x_{95}$ (mm)'); ax[1].legend(loc='upper left')
    ax[0].text(.4,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.9,.1,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch28_more4_tracer',params=dict(M1=M1,rho_p=rho_p,mu=mu,T1=T1,p1=p1))
