"""Round-6 figures for ch28: conservation form, Rayleigh-Taylor, Rayleigh circulation criterion, tank blowdown, choking."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs, sympy as sp
from scipy.integrate import solve_ivp
def fig_cons():
    N=400; x=(np.arange(N)+.5)/N; dx=1./N; T=0.4; uL,uR=1.0,0.2; u0=np.where(x<0.2,uL,uR); dt=0.5*dx/uL; n=int(round(T/dt)); dt=T/n
    uc=u0.copy(); un=u0.copy()
    for _ in range(n):
        f=np.where(uc[:-1]>=0,0.5*uc[:-1]**2,0.5*uc[1:]**2); F=np.concatenate([[0.5*uL**2],f,[0.5*uc[-1]**2]]); uc=uc-dt/dx*(F[1:]-F[:-1])
        un[1:]=un[1:]-dt/dx*un[1:]*(un[1:]-un[:-1])
    xs=0.2+0.5*(uL+uR)*T; mid=0.5*(uL+uR)
    pos=lambda u: x[np.argmax(u<mid)]
    print('exact shock speed %.3f, position %.3f; conservative: %.3f; non-conservative: %.3f'%(0.5*(uL+uR),xs,pos(uc),pos(un)))
    print('non-conservative implied speed %.3f ; mass int conservative %.4f exact %.4f ; non-cons %.4f'%((pos(un)-0.2)/T,np.sum(uc)*dx,np.sum(np.where(x<xs,uL,uR))*dx,np.sum(un)*dx))
    fig,ax=plt.subplots(figsize=(5.2,3.3)); xe=np.array([0,xs,xs,1]); ax.plot(xe,[uL,uL,uR,uR],'k-',label='exact (Rankine--Hugoniot)'); ax.plot(x,uc,'r--',label='conservative upwind'); ax.plot(x,un,'b-.',label=r'non-conservative upwind of $u_t+uu_x=0$')
    ax.set_xlabel(r'position $x$'); ax.set_ylabel(r'$u$'); ax.legend(fontsize=8,loc='upper right'); ax.set_xlim(0,1); ax.set_ylim(0,1.35); fig.tight_layout(); fs.save(fig,'ch28_more6_cons',params=dict(N=N,T=T,uL=uL,uR=uR))
def fig_rt():
    k,g,r1,r2,gam,s=sp.symbols('k g rho1 rho2 gamma sigma',positive=True); A,B,eta=sp.symbols('A B eta')
    # lower fluid 1 (z<0) phi1=A e^{kz}, upper fluid 2 phi2=B e^{-kz}; kinematic: s*eta=phi_z ; dynamic: p1-p2 = gamma*(-eta_xx)->  -gamma k^2 eta? signs: p=-rho(phi_t+g eta)
    Av=sp.solve(sp.Eq(s*eta,k*A),A)[0]; Bv=sp.solve(sp.Eq(s*eta,-k*B),B)[0]
    p1=-r1*(s*Av+g*eta); p2=-r2*(s*Bv+g*eta)   # at z=0 (phi_t=s*phi)
    eq=sp.Eq(p1-p2,gam*k**2*eta*(-1)*(-1))   # p1-p2 = -gamma*eta_xx = +gamma k^2 eta
    sol=sp.solve(eq,s**2) if False else sp.solve(sp.expand(eq.lhs-eq.rhs),s)
    print('sympy sigma(s) solutions:',[sp.simplify(q) for q in sol])
    chk=[sp.simplify(q**2-((g*k*(r2-r1)-gam*k**3)/(r1+r2))) for q in sol]; print('check sigma^2 =(gk(rho2-rho1)-gamma k^3)/(rho1+rho2): residuals',chk)
    g0=9.81; kk=np.linspace(1,1500,2000)
    def sig2(r1,r2,gm): return (g0*kk*(r2-r1)-gm*kk**3)/(r1+r2)
    cases=[('water over air, $\\gamma=0.072$',1.2,1000,0.072,'k','-'),('water over air, $\\gamma=0$',1.2,1000,0,'r','--'),('water over oil, $\\gamma=0.03$',900,1000,0.03,'b','-.')]
    fig,ax=plt.subplots(figsize=(5.2,3.3))
    for lab,a,b,gm,c,l in cases:
        s2=sig2(a,b,gm); sg=np.where(s2>0,np.sqrt(np.abs(s2)),np.nan); ax.plot(kk,sg,color=c,ls=l,label=lab)
        if gm>0:
            km=np.sqrt(g0*(b-a)/(3*gm)); kc=np.sqrt(g0*(b-a)/gm); sm=np.sqrt((g0*km*(b-a)-gm*km**3)/(a+b)); print('%s: lambda_c=%.4f m, lambda_m=%.4f m, sigma_max=%.2f 1/s (e-fold %.3f s), A=%.4f'%(lab,2*np.pi/kc,2*np.pi/km,sm,1/sm,(b-a)/(a+b)))
        else: print('%s: sigma=sqrt(A g k): at k=1000 1/m sigma=%.1f 1/s'%(lab,np.sqrt(g0*1000*(b-a)/(a+b))))
    ax.set_xlabel(r'wavenumber $k$ (m$^{-1}$)'); ax.set_ylabel(r'growth rate $\sigma$ (s$^{-1}$)'); ax.set_ylim(0,80); ax.set_xlim(0,1000); ax.legend(fontsize=8,loc='center right'); fig.tight_layout(); fs.save(fig,'ch28_more6_rt',params=dict(g=g0))
def fig_ray():
    # energy released by exchanging two rings of equal mass conserving angular momentum
    def dE(r1,r2,G1,G2): return 0.5*((G1/r2)**2+(G2/r1)**2-(G1/r1)**2-(G2/r2)**2)   # per unit mass; ring1 at r1 (G1) <-> ring2 at r2>r1 (G2)
    R1,R2=0.05,0.06; eta=R1/R2; print('eta=%.4f eta^2=%.4f'%(eta,eta**2))
    mus=np.linspace(-1,1.3,500); Om1=10.; rs=np.linspace(R1,R2,200); res=[]
    for mu in mus:
        Om2=mu*Om1; Bc=(Om1-Om2)*R1**2*R2**2/(R2**2-R1**2); Ac=Om1-Bc/R1**2; Om=Ac+Bc/rs**2; G=rs**2*Om; res.append(np.min(np.diff(G**2)))
    res=np.array(res); crit=mus[np.argmax(res>=0)]; print('inviscid Rayleigh boundary from profile: mu_c=%.4f vs eta^2=%.4f'%(crit,eta**2))
    # ring-exchange check for specific cases
    for mu in (-0.5,0.3,eta**2*0.9,eta**2*1.1,1.0):
        Om2=mu*Om1; Bc=(Om1-Om2)*R1**2*R2**2/(R2**2-R1**2); Ac=Om1-Bc/R1**2; Gf=lambda r:r**2*(Ac+Bc/r**2); r1,r2=0.052,0.058
        print('mu=%.3f: Gamma(R1)=%.4f Gamma(R2)=%.4f ; dE(exchange rings r=%.3f,%.3f)=%.4e m2/s2 (negative = energy released = unstable)'%(mu,Gf(R1),Gf(R2),r1,r2,dE(r1,r2,Gf(r1),Gf(r2))))
    fig,ax=plt.subplots(1,2,figsize=(9,3.3))
    for mu,c,l in ((-0.5,'k','-'),(0.3,'r','--'),(eta**2,'b','-.'),(1.0,'c',':')):
        Om2=mu*Om1; Bc=(Om1-Om2)*R1**2*R2**2/(R2**2-R1**2); Ac=Om1-Bc/R1**2; ax[0].plot(rs*100,rs**2*(Ac+Bc/rs**2)*1e3,color=c,ls=l,label=r'$\mu=%.2f$'%mu)
    ax[0].set_xlabel(r'radius $r$ (cm)'); ax[0].set_ylabel(r'$\Gamma=r^2\Omega$ ($10^{-3}$ m$^2$/s)'); ax[0].legend(fontsize=8,loc='lower right')
    ax[1].plot(mus,res*1e6,'k-'); ax[1].axhline(0,color='grey',ls=':'); ax[1].axvline(eta**2,color='r',ls='--',label=r'$\eta^2=%.3f$'%eta**2); ax[1].set_xlabel(r'$\mu=\Omega_2/\Omega_1$'); ax[1].set_ylabel(r'min increment of $\Gamma^2$ ($10^{-6}$ m$^4$/s$^2$)'); ax[1].legend(fontsize=8,loc='upper left')
    ax[0].text(.05,.9,'(a)',transform=ax[0].transAxes); ax[1].text(.05,.2,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch28_more6_rayleigh',params=dict(R1=R1,R2=R2,Om1=Om1))
def fig_blow():
    ga=1.4; R=287.; V=0.5; A=1e-4; T0=300.; p0=10e5; pa=101325.; rho0=p0/(R*T0); a0=np.sqrt(ga*R*T0)
    def mdot(rho):
        p=p0*(rho/rho0)**ga; T=p/(rho*R); pr=pa/p
        if pr>=1: return 0.
        if pr<=(2/(ga+1))**(ga/(ga-1)): return A*p*np.sqrt(ga/(R*T))*(2/(ga+1))**((ga+1)/(2*(ga-1)))
        return A*p*np.sqrt(2*ga/((ga-1)*R*T)*(pr**(2/ga)-pr**((ga+1)/ga)))
    pc=pa/(2/(ga+1))**(ga/(ga-1)); print('choked while p_tank>%.4f bar'%(pc/1e5)); 
    k=(A/V)*a0*rho0**(-(ga-1)/2)*(2/(ga+1))**((ga+1)/(2*(ga-1)))
    rhoc=lambda t:(rho0**(-(ga-1)/2)+k*(ga-1)/2*t)**(-2/(ga-1)); tau=1/(k*(ga-1)/2*rho0**((ga-1)/2))
    print('rho0=%.3f kg/m3 m0=%.3f kg a0=%.1f m/s; initial mdot=%.4f kg/s; closed form time constant tau=%.2f s'%(rho0,rho0*V,a0,mdot(rho0),tau))
    # time to reach pc
    rho_c=rho0*(pc/p0)**(1/ga); tc_closed=((rho_c**(-(ga-1)/2)-rho0**(-(ga-1)/2))/(k*(ga-1)/2)); print('closed-form time to unchoke %.3f s'%tc_closed)
    tt=np.linspace(0,60,3000); sol2=solve_ivp(lambda t,y:[-mdot(y[0])/V],[0,60],[rho0],rtol=1e-10,atol=1e-12,t_eval=tt)
    rho=sol2.y[0]; p=p0*(rho/rho0)**ga; md=np.array([mdot(r) for r in rho]); 
    tc_num=tt[np.argmax(p<pc)]; print('numerical time to unchoke %.3f s'%tc_num)
    for pt in (0.5e6,0.2e6,1.2e5,1.05e5): print('p drops to %.2f bar at t=%.2f s'%(pt/1e5,tt[np.argmax(p<pt)]))
    print('mass check: integral mdot dt=%.4f kg vs mass lost %.4f kg (60 s)'%(np.trapezoid(md,tt),(rho0-rho[-1])*V))
    t1=np.linspace(0,tc_closed,200)
    mask=tt<=tc_num; err=np.max(abs(np.interp(tt[mask],t1,rhoc(t1))-rho[mask]))/rho0 if False else np.max(abs(rhoc(tt[mask])-rho[mask]))/rho0; print('max |closed-form - ODE| density in choked phase / rho0 = %.2e'%err)
    fig,ax=plt.subplots(1,2,figsize=(9,3.3)); ax[0].plot(tt,p/1e5,'k-',label='tank pressure'); ax[0].plot(tt[mask],rhoc(tt[mask])**0*p0*(rhoc(tt[mask])/rho0)**ga/1e5,'r--',label='closed form (choked)'); ax[0].axhline(pc/1e5,color='b',ls=':',label='unchoking pressure'); ax[0].axhline(pa/1e5,color='grey',ls='-.',label='ambient'); ax[0].set_xlabel('time (s)'); ax[0].set_ylabel('tank pressure (bar)'); ax[0].legend(fontsize=8,loc='upper right')
    ax[1].plot(tt,md*1e3,'k-'); ax[1].axvline(tc_num,color='b',ls=':'); ax[1].set_xlabel('time (s)'); ax[1].set_ylabel(r'mass flow rate $\dot m$ (g/s)'); ax[0].text(.05,.2,'(a)',transform=ax[0].transAxes); ax[1].text(.8,.9,'(b)',transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig,'ch28_more6_blow',params=dict(V=V,A=A,p0=p0,T0=T0))
def fig_choke():
    ga=1.4; pr=np.linspace(0,1,500); pcr=(2/(ga+1))**(ga/(ga-1)); psi=lambda r: np.sqrt(2*ga/(ga-1)*(r**(2/ga)-r**((ga+1)/ga)))
    fl=lambda r: psi(r)/np.sqrt(ga) # mdot*sqrt(R T0)/(A p0)=psi
    mx=psi(pcr); print('p*/p0=%.5f; psi_max=%.5f (analytic sqrt(ga)*(2/(ga+1))^((ga+1)/(2(ga-1)))=%.5f)'%(pcr,mx,np.sqrt(ga)*(2/(ga+1))**((ga+1)/(2*(ga-1)))))
    real=np.where(pr<pcr,mx,psi(pr)); fig,ax=plt.subplots(figsize=(5.2,3.3)); ax.plot(pr,real,'k-',label='actual (choked for $p_b/p_0<%.3f$)'%pcr); ax.plot(pr[pr<pcr],psi(pr[pr<pcr]),'r--',label='subsonic formula continued (not physical)'); ax.axvline(pcr,color='b',ls=':')
    ax.set_xlabel(r'back-pressure ratio $p_b/p_0$'); ax.set_ylabel(r'$\dot m\sqrt{RT_0}/(Ap_0)$'); ax.legend(fontsize=8,loc='lower left'); ax.set_ylim(0,0.8); fig.tight_layout(); fs.save(fig,'ch28_more6_choke',params=dict(gamma=ga))
    for m in (0.5,1,2,3): print('M=%.1f: u/a=%.1f ; Mach cone half-angle %s'%(m,m,'%.1f deg'%np.degrees(np.arcsin(1/m)) if m>1 else '-'))
if __name__=='__main__':
    for f in (fig_cons,fig_rt,fig_ray,fig_blow,fig_choke): print('---',f.__name__); f()
