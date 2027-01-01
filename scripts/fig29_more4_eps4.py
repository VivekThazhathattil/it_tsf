"""Four estimators of the dissipation rate applied to a Gaussian synthetic record with a Pope-model spectrum (true eps=1, nu=1, eta=1)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, fig29_more4_lib as L
from scipy.integrate import trapezoid as tz
from fig29_more4_mi import gauss_record
C1=18/55*1.5; C2=1.97
if __name__=='__main__':
    E,kt=L.pope(400.); E11=L.E11_of(E); kk=L.kk; up2=tz(E11,kk); N=2**20; dx=0.5; u=gauss_record(E11,kk,N,dx); print('record std',u.std(),'target',np.sqrt(up2))
    k=2*np.pi*np.fft.rfftfreq(N,dx); dk=k[1]-k[0]; P=abs(np.fft.rfft(u))**2*2/N**2/dk   # one-sided E11 estimate (per unit k)
    # (a) gradient
    ux=np.fft.irfft(1j*k*np.fft.rfft(u),N); e_a=15*np.mean(ux**2); e_a2=15*np.mean((np.diff(u)/dx)**2); print('gradient (spectral deriv)',e_a,'2nd-order finite difference',e_a2,'exact model',15*tz(kk**2*E11,kk))
    # (b) spectrum windows
    def e_spec(k1,k2):
        m=(k>=k1)&(k<=k2); return (np.mean(P[m]*k[m]**(5/3))/C1)**1.5
    wins=[(1e-3,3e-3),(3e-3,1e-2),(1e-2,3e-2),(3e-2,1e-1)]; es=[e_spec(*w) for w in wins]; print('spectrum windows',wins,es)
    # (c) S2 windows
    def S(n,p): d=u[n:]-u[:-n]; return np.mean(d**p)
    def e_S2(r1,r2): rs=np.unique(np.round(np.logspace(np.log10(r1),np.log10(r2),8)/dx).astype(int)); return np.mean([(S(n,2)/C2)**1.5/(n*dx) for n in rs])
    rw=[(10,30),(30,100),(100,300),(300,1000)]; e2=[e_S2(*w) for w in rw]; print('S2 windows',rw,e2)
    # (d) third order
    e3=[-1.25*S(int(round(r/dx)),3)/r for r in (30,100,300,1000)]; sk=[S(int(round(r/dx)),3)/S(int(round(r/dx)),2)**1.5 for r in (30,100,300,1000)]; print('4/5 estimates',e3,'skewness of increments',sk)
    # (e) u'^3/L
    rr=np.arange(0,30000,1.0); f=np.array([tz(E11*np.cos(kk*r),kk)/up2 for r in rr[::50]]); Lint=tz(f,rr[::50]); print('L_int',Lint,'u3/L',np.sqrt(up2)**3/Lint,'eps L/u^3',Lint/np.sqrt(up2)**3)
    rcomp=np.logspace(0.5,3.5,40); S2c=np.array([(S(int(round(r/dx)),2)/C2)**1.5/r for r in rcomp]); S3c=np.array([-1.25*S(int(round(r/dx)),3)/r for r in rcomp])
    km=np.logspace(-3.2,0,60); idx=np.unique(np.searchsorted(k,km)); Pb=np.array([np.mean(P[(k>=a)&(k<a*1.15)]*k[(k>=a)&(k<a*1.15)]**(5/3)) for a in km[:-1] if ((k>=a)&(k<a*1.15)).any()]); kb=np.array([a*1.07 for a in km[:-1] if ((k>=a)&(k<a*1.15)).any()])
    fig,ax=plt.subplots(1,2,figsize=(9.4,3.4))
    ax[0].loglog(kb,(Pb/C1)**1.5,'k-',label='record'); ax[0].loglog(kb,(np.interp(kb,kk,E11)*kb**(5/3)/C1)**1.5,'r--',label='model $E_{11}$')
    for w in wins: ax[0].axvspan(*w,color='0.9',zorder=0)
    ax[0].axhline(1,color='grey',lw=.7,ls=':'); ax[0].set_xlabel(r'$k\eta$'); ax[0].set_ylabel(r'$[E_{11}k^{5/3}/C_1]^{3/2}/\varepsilon$'); ax[0].legend(fontsize=8,loc='lower left'); ax[0].set_ylim(3e-2,5)
    ax[1].loglog(rcomp,S2c,'k-',label=r'from $S_2$: $[S_2/C_2]^{3/2}/r$'); ax[1].loglog(rcomp,abs(S3c),'r--',label=r'from $S_3$: $|{-}\frac{5}{4}S_3/r|$'); ax[1].axhline(1,color='grey',lw=.7,ls=':')
    ax[1].set_xlabel(r'$r/\eta$'); ax[1].set_ylabel(r'estimate of $\varepsilon/\varepsilon_{\rm true}$'); ax[1].legend(fontsize=8,loc='upper right'); ax[1].set_ylim(1e-3,1e2)
    ax[0].text(.85,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.03,.9,'(b)',transform=ax[1].transAxes)
    fig.tight_layout(); fs.save(fig,'ch29_more4_eps4',params=dict(Re_lambda=400,N=N,dx_eta=dx,C1=C1,C2=C2))
