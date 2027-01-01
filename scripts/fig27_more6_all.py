"""ch27 round 6: Couette transient growth ~Re^2 (alpha=0), Mathieu/Faraday Floquet, rotating convection onset, critical slowing down, wall-plume transition estimate, sub/supercritical hysteresis."""
import numpy as np, figstyle as fs
from numpy.polynomial import chebyshev as C
from scipy.linalg import expm, cholesky, svdvals, solve
from scipy.optimize import minimize_scalar, brentq
from scipy.integrate import solve_ivp
plt = fs.plt
def pm(s): print(s, flush=True)
# ---- A Couette streamwise-independent transient growth
pm('--- A Couette alpha=0')
yq,wq=np.polynomial.legendre.leggauss(160)
def basis(N,kind):
    pre=C.chebmul([1,0,-1],[1,0,-1]) if kind=='v' else np.array([1,0,-1.])
    B=[];D1=[];D2=[]
    for n in range(N):
        t=np.zeros(n+1); t[n]=1; p=C.chebmul(pre,t); B.append(C.chebval(yq,p)); d1=C.chebder(p); D1.append(C.chebval(yq,d1)); D2.append(C.chebval(yq,C.chebder(d1)) if len(d1)>1 else 0*yq)
    return np.array(B),np.array(D1),np.array(D2)
def system(N,beta,Re):
    Bv,Dv,D2v=basis(N,'v'); Be,De,_=basis(N,'e'); W=wq
    ip=lambda a,b:(a*W)@b.T
    M=ip(Dv,Dv)+beta**2*ip(Bv,Bv); S=ip(D2v,D2v)+2*beta**2*ip(Dv,Dv)+beta**4*ip(Bv,Bv)
    Ge=ip(Be,Be); P=ip(De,De)+beta**2*ip(Be,Be); Cc=ip(Be,Bv)
    Lv=-np.linalg.solve(M,S)/Re; Le=-np.linalg.solve(Ge,P)/Re; Lc=-beta*np.linalg.solve(Ge,Cc)
    L=np.block([[Lv,np.zeros((N,N))],[Lc,Le]]); Q=np.block([[M,np.zeros((N,N))],[np.zeros((N,N)),Ge]]); return L,Q
def Gmax(Re,beta,N=36,ts=None):
    L,Q=system(N,beta,Re); F=cholesky(Q); Fi=np.linalg.inv(F)
    best=(0,0)
    for t in ts:
        s=svdvals(F@expm(L*t)@Fi)[0]**2
        if s>best[0]: best=(s,t)
    return best
for N in [24,36,48]:
    pm('N=%d: G(Re=200,beta=1.6,t=%.1f scan) = %s'%(N,0,Gmax(200,1.6,N,np.linspace(5,60,23))))
res=[]
for Re in [100,200,400,800]:
    ts=np.linspace(0.05*Re,0.5*Re,30)
    f=lambda b:-Gmax(Re,b,36,ts)[0]; r=minimize_scalar(f,bounds=(0.8,3.0),method='bounded',options=dict(xatol=1e-2)); G,t=Gmax(Re,r.x,36,np.linspace(0.05*Re,0.5*Re,60))
    res.append((Re,r.x,G,t)); pm('Re=%d beta_opt=%.3f Gmax=%.2f  Gmax/Re^2=%.3e  t_opt=%.1f  t_opt/Re=%.4f'%(Re,r.x,G,G/Re**2,t,t/Re))
sl=np.polyfit(np.log([r[0] for r in res]),np.log([r[2] for r in res]),1)[0]; pm('log-log slope of Gmax vs Re: %.3f'%sl)
Re0=400; b0=res[2][1]; L,Q=system(36,b0,Re0); F=cholesky(Q); Fi=np.linalg.inv(F); tt=np.linspace(0,400,200); Gt=[svdvals(F@expm(L*t)@Fi)[0]**2 for t in tt]
# no-coupling check
Lnc=L.copy(); Lnc[36:,:36]=0; pm('without the lift-up coupling max G = %.4f'%max(svdvals(F@expm(Lnc*t)@Fi)[0]**2 for t in [0,10,50,200]))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(tt,Gt,'k-'); ax[0].set_xlabel('time $t$ ($h/U_w$)'); ax[0].set_ylabel('energy gain $G(t)$, $Re=400$')
R=np.array([r[0] for r in res]); G=np.array([r[2] for r in res]); ax[1].loglog(R,G,'ko',label='computed'); ax[1].loglog(R,G[0]*(R/R[0])**2,'r--',label='$\\propto Re^2$'); ax[1].set_xlabel('Reynolds number $Re=U_wh/\\nu$'); ax[1].set_ylabel('$\\max_{t,\\beta}G$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch27_more6_couette',params=dict(N=36))
# ---- B Mathieu / Faraday
pm('--- B Mathieu')
def mult(eps,Om,gam,w0=1.0):
    T=2*np.pi/Om
    f=lambda t,y:[y[1],-2*gam*y[1]-w0**2*(1+eps*np.cos(Om*t))*y[0]]
    cols=[solve_ivp(f,[0,T],e,rtol=1e-10,atol=1e-12).y[:,-1] for e in ([1,0],[0,1])]; M=np.array(cols).T; return np.max(np.abs(np.linalg.eigvals(M)))
gam=0.02; epsc=lambda Om:brentq(lambda e:mult(e,Om,gam)-1,1e-4,0.6)
pm('threshold at exact resonance Om=2: numerical %.5f ; 4 gamma/w0=%.5f'%(epsc(2.0),4*gam))
Oms=np.linspace(1.9,2.1,21); en=np.array([epsc(O) for O in Oms]); an=np.sqrt(np.maximum(16*(gam**2+((Oms-2)/2)**2),0)) # (eps w0/4)^2=gam^2+(Delta/2)^2
for O,e1,e2 in list(zip(Oms,en,an))[::4]: pm('Om=%.3f eps_c numerical %.5f formula %.5f'%(O,e1,e2))
sg=lambda eps:np.log(mult(eps,2.0,gam))/(2*np.pi/2.0); pm('growth rate at eps=0.12: Floquet %.5f ; averaged theory sqrt((eps/4)^2-0)-gam=%.5f'%(sg(0.12),0.12/4-gam))
nu_=1e-6; sig=0.072; rho=998.; g=9.81; fd=50.; w=2*np.pi*fd/2
k=brentq(lambda k:g*k+sig*k**3/rho-w**2,1,1e5); pm('Faraday: drive 50 Hz, wave 25 Hz: k=%.1f 1/m, wavelength %.2f mm (gravity-only k=%.0f, capillary-only k=%.0f)'%(k,2*np.pi/k*1e3,w**2/g,(w**2*rho/sig)**(1/3)))
gm_=2*nu_*k**2; pm('viscous amplitude decay rate 2 nu k^2=%.3f 1/s; eps_c=4 gamma/omega0=%.4f'%(gm_,4*gm_/w))
# effective modulation of omega0^2: g -> g + a cos: delta omega0^2 = a k ; eps=a k/omega0^2
ac=4*gm_/w*w**2/k; pm('critical forcing acceleration a_c = eps_c omega0^2/k = %.3f m/s^2 = %.3f g (bulk damping only)'%(ac,ac/g))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(Oms/2,en,'ko',ms=3,label='Floquet (numerical)'); ox=np.linspace(1.9,2.1,200); ax[0].plot(ox/2,np.sqrt(16*(gam**2+((ox-2)/2)**2)),'r--',label='averaged theory'); ax[0].set_ylim(0,0.5); ax[0].set_xlabel('drive frequency / (2 natural frequency)'); ax[0].set_ylabel('critical modulation $\\varepsilon_c$'); ax[0].legend(fontsize=8,loc='upper center')
f=lambda t,y:[y[1],-2*gam*y[1]-(1+0.12*np.cos(2*t))*y[0]]; so=solve_ivp(f,[0,150],[1e-3,0],rtol=1e-9,atol=1e-14,max_step=0.05); ax[1].semilogy(so.t,np.abs(so.y[0])+1e-12,'k-',lw=0.7,label='$\\varepsilon=0.12$'); ax[1].semilogy(so.t,1e-3*np.exp(sg(0.12)*so.t),'r--',label='Floquet growth rate'); ax[1].set_xlabel('time $\\omega_0t$'); ax[1].set_ylabel('$|x|$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig,'ch27_more6_mathieu',params=dict(gamma=gam))
# ---- C rotating convection
pm('--- C rotating'); P2=np.pi**2
def Ra_of(k2,Ta): return ((P2+k2)**3+P2*Ta)/k2
def crit(Ta):
    r=minimize_scalar(lambda x:Ra_of(np.exp(x),Ta),bounds=(np.log(1),np.log(1e5)),method='bounded',options=dict(xatol=1e-10)); return Ra_of(np.exp(r.x),Ta),np.sqrt(np.exp(r.x))
for Ta in [0,1e2,1e3,1e4,1e5,1e6,1e8]:
    Rc,kc=crit(Ta); asy=3*(P2*Ta/2)**(2/3); pm('Ta=%g Ra_c=%.2f k_c=%.4f (k_c/pi=%.4f) asymptote %.2f ratio %.4f ; lambda_c/d=%.4f'%(Ta,Rc,kc,kc/np.pi,asy,Rc/asy if Ta>0 else 0,2*np.pi/kc))
pm('27 pi^4/4=%.3f'%(27*np.pi**4/4)); Om=1.0; d=0.01; Ta=4*Om**2*d**4/nu_**2; Rc,kc=crit(Ta); pm('example water d=1 cm, Omega=1 rad/s: Ta=%.3g, Ra_c=%.1f, lambda_c=%.2f mm vs nonrotating %.1f / %.2f mm'%(Ta,Rc,2*np.pi/kc*d*1e3,27*np.pi**4/4,2*np.pi/(np.pi/np.sqrt(2))*d*1e3))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); kk=np.linspace(0.5,12,500)
for Ta,cl,ls in [(0,'k','-'),(1e3,'r','--'),(1e4,'b','-.'),(1e5,'g',':')]:
    ax[0].semilogy(kk,Ra_of(kk**2,Ta),color=cl,ls=ls,label='$Ta=%g$'%Ta); Rc,kc=crit(Ta); ax[0].plot([kc],[Rc],'o',color=cl,ms=4)
ax[0].set_ylim(500,3e5); ax[0].set_xlabel('horizontal wavenumber $k d$'); ax[0].set_ylabel('marginal Rayleigh number'); ax[0].legend(fontsize=8,loc='upper right')
Tg=np.logspace(0,8,60); ax[1].loglog(Tg,[crit(t)[0] for t in Tg],'k-',label='exact minimum'); ax[1].loglog(Tg,3*(P2*Tg/2)**(2/3),'r--',label='$3(\\pi^2Ta/2)^{2/3}$'); ax[1].set_xlabel('Taylor number $Ta=4\\Omega^2d^4/\\nu^2$'); ax[1].set_ylabel('critical Rayleigh number'); ax[1].legend(fontsize=8,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch27_more6_rotconv')
# ---- D critical slowing down
pm('--- D slowing'); rng=np.random.default_rng(5); sg_=0.02; dt=0.05; nst=600000; out=[]
for Re in [50,60,70,80,90,95]:
    mu=(Re-100)/100.; A=0.; xs=np.empty(nst); noise=rng.standard_normal(nst)*sg_*np.sqrt(dt)
    for i in range(nst): A+=(mu*A-A**3)*dt+noise[i]; xs[i]=A
    xs=xs[2000:]; xe=xs[::20]; var=xe.var(); ph=np.corrcoef(xe[:-1],xe[1:])[0,1]; tau=-1/np.log(ph)*1.0; out.append((Re,mu,var,tau)); pm('Re=%d mu=%.2f var=%.3e (theory sigma^2/(2|mu|)=%.3e) tau=%.2f (theory 1/|mu|=%.2f)'%(Re,mu,var,sg_**2/(2*abs(mu)),tau,1/abs(mu)))
Rr=np.array([o[0] for o in out]); iv=1/np.array([o[2] for o in out]); it=1/np.array([o[3] for o in out])
p1=np.polyfit(Rr,iv,1); p2=np.polyfit(Rr,it,1); pm('Re_c from 1/variance extrapolation: %.2f ; from 1/tau extrapolation: %.2f (true 100)'%(-p1[1]/p1[0],-p2[1]/p2[0]))
Rr2=Rr[:3]; p1b=np.polyfit(Rr2,iv[:3],1); p2b=np.polyfit(Rr2,it[:3],1); pm('using only the three lowest Re (50,60,70): %.1f and %.1f'%(-p1b[1]/p1b[0],-p2b[1]/p2b[0]))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); ax[0].plot(Rr,iv,'ko',label='$1/\\mathrm{var}$'); xr=np.linspace(40,105,50); ax[0].plot(xr,np.polyval(p1,xr),'r--'); ax[0].axvline(100,color='c',ls=':'); ax[0].set_xlabel('Reynolds number'); ax[0].set_ylabel('1/variance'); ax[0].set_xlim(40,105); ax[0].set_ylim(0,None)
ax[1].plot(Rr,it,'ks',label='$1/\\tau$'); ax[1].plot(xr,np.polyval(p2,xr),'r--'); ax[1].axvline(100,color='c',ls=':'); ax[1].set_xlabel('Reynolds number'); ax[1].set_ylabel('1/(autocorrelation time)'); ax[1].set_xlim(40,105); ax[1].set_ylim(0,None); fig.tight_layout(); fs.save(fig,'ch27_more6_slowing')
# ---- E plume / wall transition
pm('--- E wall'); gg=9.81; nuA=1.6e-5; alA=2.25e-5; Tf=310.; 
for dT in [10,30,60]:
    k_=gg/Tf*dT/(nuA*alA); xc=(1e9/k_)**(1/3); pm('dT=%d K: g beta dT/(nu alpha)=%.3g 1/m3 ; x_tr=%.3f m ; scale delta=x Ra^-1/4=%.2f mm; velocity scale sqrt(g beta dT x)=%.2f m/s'%(dT,k_,xc,xc*1e9**-0.25*1e3,np.sqrt(gg/Tf*dT*xc)))
fig,ax=plt.subplots(figsize=(5.2,3.3)); xg=np.linspace(0.01,2,300)
for dT,cl,ls in [(10,'k','-'),(30,'r','--'),(60,'b','-.')]: ax.loglog(xg,gg/Tf*dT*xg**3/(nuA*alA),color=cl,ls=ls,label='$\\Delta T=%d$ K'%dT)
ax.axhline(1e9,color='c',ls=':',label='$Ra_x=10^9$'); ax.set_xlabel('height $x$ (m)'); ax.set_ylabel('local Rayleigh number $Ra_x$'); ax.legend(fontsize=8,loc='upper left'); fig.tight_layout(); fs.save(fig,'ch27_more6_wall')
# ---- F hysteresis
pm('--- F hysteresis'); rng=np.random.default_rng(2); dt=0.02; rate=5e-4; sg_=2e-3
def sweep(sub,mu0,mu1):
    n=int(abs(mu1-mu0)/rate/dt); mus=np.linspace(mu0,mu1,n); A=0.01 if mu0<0 else (1.0 if sub else np.sqrt(max(mu0,1e-9))); path=np.empty(n); nz=rng.standard_normal(n)*sg_*np.sqrt(dt)
    for i,mu in enumerate(mus):
        A+=((mu*A+A**3-A**5) if sub else (mu*A-A**3))*dt+nz[i]; path[i]=A
    return mus,path
mu_u,A_u=sweep(True,-0.4,0.3); mu_d,A_d=sweep(True,0.3,-0.4)
ju=mu_u[np.argmax(np.abs(A_u)>0.5)]; jd=mu_d[np.argmax(np.abs(A_d)<0.5)]; pm('subcritical: jump up at mu=%.3f (theory 0 plus delay), jump down at mu=%.3f (theory -0.25)'%(ju,jd))
mu_u2,A_u2=sweep(False,-0.4,0.3); mu_d2,A_d2=sweep(False,0.3,-0.4)
ju2=mu_u2[np.argmax(np.abs(A_u2)>0.5*np.sqrt(0.3))]; pm('supercritical: |A| reaches half its final value at mu=%.3f on the way up;'%ju2); pm('supercritical: A at mu=0.1 up %.3f down %.3f (theory %.3f) ; at mu=0.0 up %.3f down %.3f'%(abs(A_u2[np.argmin(abs(mu_u2-0.1))]),A_d2[np.argmin(abs(mu_d2-0.1))],np.sqrt(0.1),A_u2[np.argmin(abs(mu_u2))],A_d2[np.argmin(abs(mu_d2))]))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1)); mm=np.linspace(-0.25,0.3,300)
ax[0].plot(mu_u,A_u,'r-',lw=0.8,label='sweep up'); ax[0].plot(mu_d,A_d,'b-',lw=0.8,label='sweep down'); ax[0].plot(mm,np.sqrt((1+np.sqrt(1+4*mm))/2),'k--',lw=0.8); ax[0].plot(mm[mm<0],np.sqrt(np.maximum((1-np.sqrt(1+4*mm[mm<0]))/2,0)),'k:',lw=0.8); ax[0].axhline(0,color='k',lw=0.4); ax[0].set_xlabel('control parameter $\\mu$'); ax[0].set_ylabel('amplitude $A$'); ax[0].legend(fontsize=8,loc='upper left'); ax[0].set_ylim(-0.1,1.3)
ax[1].plot(mu_u2,A_u2,'r-',lw=0.8,label='sweep up'); ax[1].plot(mu_d2,A_d2,'b--',lw=0.8,label='sweep down'); ax[1].plot(mm[mm>0],np.sqrt(mm[mm>0]),'k:',lw=0.8); ax[1].set_xlabel('control parameter $\\mu$'); ax[1].set_ylabel('amplitude $A$'); ax[1].legend(fontsize=8,loc='upper left'); ax[1].set_ylim(-0.1,0.7); fig.tight_layout(); fs.save(fig,'ch27_more6_hyst')
