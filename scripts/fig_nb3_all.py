import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, math, figstyle as fs
import matplotlib.pyplot as plt
from scipy import stats, special
from scipy.integrate import solve_ivp
C=fs.C; LS=fs.LS; rng=np.random.default_rng(3)
def sv(fig,name,**kw): fig.tight_layout(); fs.save(fig,name,**kw); print('saved',name,flush=True)
# 1 Borel-Cantelli
fig,ax=plt.subplots(1,2,figsize=(7,3),sharey=True); N=10**6; n=np.arange(1,N+1)
for a,(pw,t) in zip(ax,((2,'(a)'),(1,'(b)'))):
    p=1.0/n**pw
    for r in range(5):
        c=np.cumsum(rng.random(N)<p); a.semilogx(n,c,color='krbcm'[r],ls=LS[r%4])
    a.set_xlabel('$n$'); a.text(0.05,0.9,f'{t} $P(A_n)=1/n^{pw}$' if pw==2 else f'{t} $P(A_n)=1/n$',transform=a.transAxes)
ax[0].set_ylabel('occurrences up to $n$'); sv(fig,'ch20_note_nb3_bc')
# 2 tails
nu_l=[3,10]; x=np.linspace(0,8,801); fig,ax=plt.subplots(1,2,figsize=(7,3))
ax[0].semilogy(x,stats.norm.pdf(x),'k-',label='Gaussian')
for i,nu in enumerate(nu_l):
    sc=np.sqrt((nu-2)/nu); ax[0].semilogy(x,stats.t.pdf(x/sc,nu)/sc,color='rb'[i],ls=LS[i+1],label=f'$t_{{{nu}}}$')
ax[0].set_ylim(1e-12,1); ax[0].set_xlabel('$x$ (unit variance)'); ax[0].set_ylabel('density $f(x)$'); ax[0].legend()
xs=np.logspace(-1,2,200)
ax[1].loglog(xs,stats.norm.sf(xs),'k-',label='Gaussian'); ax[1].loglog(xs,np.exp(-xs),'r--',label='exponential')
ax[1].loglog(xs,stats.t.sf(xs,3),'b-.',label='$t_3$ (not rescaled)'); ax[1].loglog(xs,1/(1+xs)**1.5,'c:',label='Pareto $\\alpha=1.5$')
ax[1].set_ylim(1e-12,1); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('survival function $S(x)$'); ax[1].legend(fontsize=7); sv(fig,'ch22_note_nb3_tails')
# 3 QQ
fig,ax=plt.subplots(1,2,figsize=(7,3)); nq=1000; pp=(np.arange(1,nq+1)-0.5)/nq; th=stats.norm.ppf(pp)
for a,(nm,s) in zip(ax,(('Gaussian sample',rng.standard_normal(nq)),('$t_3$ sample',stats.t.rvs(3,size=nq,random_state=5)))):
    s=np.sort((s-s.mean())/s.std()); a.plot(th,s,'ko',ms=2); a.plot([-4,4],[-4,4],'r--'); a.set_xlabel('Gaussian quantile'); a.set_ylabel('sample quantile'); a.text(0.05,0.9,nm,transform=a.transAxes)
sv(fig,'ch22_note_nb3_qq')
# 4 running std
fig,ax=plt.subplots(figsize=(5.2,3.3)); M=10**6; ks=np.unique(np.logspace(1,6,60).astype(int))
for i,(nm,d) in enumerate((('Gaussian',rng.standard_normal(M)),('$t_5$',rng.standard_t(5,M)),('$t_2$',rng.standard_t(2,M)),('Cauchy $t_1$',rng.standard_cauchy(M)))):
    cs=np.cumsum(d); cs2=np.cumsum(d*d); m=cs[ks-1]/ks; ax.loglog(ks,np.sqrt(np.maximum(cs2[ks-1]/ks-m*m,1e-30)),color='krbc'[i],ls=LS[i],label=nm)
ax.set_xlabel('number of samples $n$'); ax.set_ylabel('sample standard deviation'); ax.legend(); sv(fig,'ch22_note_nb3_runstd')
# 5 coverage
fig,ax=plt.subplots(figsize=(5.2,3.3)); nn=np.arange(2,41); ax.plot(nn,100*(2*stats.t.cdf(1.96,nn-1)-1),'k-',label='interval $\\bar x\\pm1.96\\,s/\\sqrt{n}$'); ax.plot(nn,95+0*nn,'r--',label='interval with $t_{n-1}$ quantile')
ax.set_xlabel('sample size $n$'); ax.set_ylabel('actual coverage (%)'); ax.legend(); sv(fig,'ch22_note_nb3_ci')
# 6 MI t
fig,ax=plt.subplots(figsize=(5.2,3.3)); rho=np.linspace(0,0.97,100)
def Ibt(nu,r):
    g=special.gammaln; ps=special.digamma
    return -0.5*np.log(1-r**2)+g(nu/2)+g((nu+2)/2)-2*g((nu+1)/2)+(nu+1)*(ps((nu+1)/2)-ps(nu/2))-(nu+2)/nu
for i,nu in enumerate((1,3,10,50)): ax.plot(rho,Ibt(nu,rho),color='krbc'[i],ls=LS[i],label=f'$\\nu={nu}$')
ax.plot(rho,-0.5*np.log(1-rho**2),'m:',label='Gaussian'); ax.set_xlabel('correlation parameter $\\rho$'); ax.set_ylabel('$I(X;Y)$ (nats)'); ax.legend(); sv(fig,'ch22_note_nb3_mit')
# 7 sierpinski
v=np.array([[0,0],[1,0],[.5,np.sqrt(3)/2]]); pt=np.array([.3,.3]); P=np.empty((400000,2)); ri=rng.integers(3,size=400000)
for i in range(len(P)): pt=(pt+v[ri[i]])/2; P[i]=pt
P=P[100:]; ks=np.arange(2,9); cnt=[len(np.unique(np.floor(P/2.0**-k).astype(int),axis=0)) for k in ks]
fig,ax=plt.subplots(1,2,figsize=(7,3.2)); ax[0].plot(P[:60000,0],P[:60000,1],'k.',ms=0.6); ax[0].set_aspect('equal'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$')
ax[1].loglog(2.0**ks,cnt,'ko-',label='box counts'); ax[1].loglog(2.0**ks,cnt[2]*(2.0**ks/2.0**ks[2])**1.585,'r--',label='slope $\\ln3/\\ln2=1.585$'); ax[1].loglog(2.0**ks,cnt[2]*(2.0**ks/2.0**ks[2])**2,'b-.',label='slope 2 (area filling)')
ax[1].set_xlabel('$1/\\varepsilon$'); ax[1].set_ylabel('occupied boxes $N(\\varepsilon)$'); ax[1].legend(fontsize=7); sv(fig,'ch23_note_nb3_sierp'); print('box counts',cnt)
# 8 multifractal
p=.7; q=np.linspace(-6,6,241); tau=-np.log2(p**q+(1-p)**q); al=np.gradient(tau,q); f=q*al-tau
fig,ax=plt.subplots(1,2,figsize=(7,3)); ax[0].plot(q,tau,'k-',label='binomial, $p=0.7$'); ax[0].plot(q,q-1,'r--',label='monofractal line $(q-1)D$ with $D=1$'); ax[0].set_xlabel('$q$'); ax[0].set_ylabel('$\\tau(q)$'); ax[0].legend(fontsize=7)
ax[1].plot(al,f,'k-'); ax[1].plot([al.min(),al.max()],[0,0],'k:',lw=0.5); ax[1].set_xlabel('local exponent $\\alpha$'); ax[1].set_ylabel('$f(\\alpha)$'); sv(fig,'ch23_note_nb3_multifrac')
# 9 oscillator + Liouville
fig,ax=plt.subplots(1,2,figsize=(7,3.2)); m=.1;k=10.; th=np.linspace(0,2*np.pi,200)
for i,E in enumerate((0.1,0.3,0.5)): ax[0].plot(np.sqrt(2*E/k)*np.cos(th),np.sqrt(2*m*E)*np.sin(th),color='krb'[i],ls=LS[i],label=f'$E={E}$ J')
ax[0].set_xlabel('position $x$ (m)'); ax[0].set_ylabel('momentum $p=mv$ (kg m/s)'); ax[0].legend(fontsize=7)
th0=np.linspace(0,2*np.pi,400,endpoint=False); x0=1.0+0.4*np.cos(th0); p0=0.0+0.4*np.sin(th0)
def pend(t,y): n=len(y)//2; return np.concatenate([y[n:],-np.sin(y[:n])])
def area(x,y): return 0.5*abs(np.dot(x,np.roll(y,-1))-np.dot(y,np.roll(x,-1)))
for i,T in enumerate((0,1.5,3,4.5)):
    s=solve_ivp(pend,[0,max(T,1e-9)],np.concatenate([x0,p0]),rtol=1e-11,atol=1e-11).y[:,-1]; xx,pp=s[:400],s[400:]
    ax[1].plot(np.append(xx,xx[0]),np.append(pp,pp[0]),color='krbc'[i],ls=LS[i],label=f'$t={T}$, area {area(xx,pp):.4f}')
ax[1].set_xlabel('angle $\\theta$'); ax[1].set_ylabel('angular velocity $\\dot\\theta$'); ax[1].legend(fontsize=7); sv(fig,'ch23_note_nb3_osc'); print('area0',area(x0,p0))
# 10 Lorenz
def lor(t,s): return [10*(s[1]-s[0]),s[0]*(28-s[2])-s[1],s[0]*s[1]-8/3*s[2]]
sol=solve_ivp(lor,[0,60],[1,1,20],rtol=1e-10,atol=1e-10,dense_output=True); s0=sol.sol(30); tt=np.linspace(0,40,801)
a=solve_ivp(lor,[0,40],s0,rtol=1e-12,atol=1e-12,dense_output=True); b=solve_ivp(lor,[0,40],s0+np.array([1e-8,0,0]),rtol=1e-12,atol=1e-12,dense_output=True)
fig,ax=plt.subplots(1,2,figsize=(7,3.2)); ts=np.linspace(30,60,6000); tr=sol.sol(ts); ax[0].plot(tr[0],tr[2],'k-',lw=0.4); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$z$')
d=np.linalg.norm(a.sol(tt)-b.sol(tt),axis=0); ax[1].semilogy(tt,d,'k-',label='two Lorenz trajectories'); ax[1].semilogy(tt,1e-8*np.exp(0.927*tt),'r--',label='$10^{-8}\\mathrm{e}^{\\lambda_1 t}$, $\\lambda_1=0.93$'); ax[1].set_xlabel('time $t$'); ax[1].set_ylabel('separation $|\\delta s|$'); ax[1].legend(fontsize=7); sv(fig,'ch23_note_nb3_lorenz')
# 11 Hopf
fig,ax=plt.subplots(figsize=(5.2,3.3)); mu=np.linspace(-0.25,0.3,300)
ax.plot(mu[mu>0],np.sqrt((-1+np.sqrt(1+4*mu[mu>0]))/2),'k-',label='supercritical ($\\ell_1<0$)')
m2=mu[mu>=-0.25]; ax.plot(m2,np.sqrt((1+np.sqrt(1+4*m2))/2),'r--',label='subcritical, stable cycle'); m3=mu[(mu>=-0.25)&(mu<0)]; ax.plot(m3,np.sqrt((1-np.sqrt(1+4*m3))/2),'b-.',label='subcritical, unstable cycle'); ax.plot([-0.4,0],[0,0],'k-',lw=0.8); ax.plot([0,0.3],[0,0],'k:',lw=0.8)
def run(mu0,mu1,l,steps=60000,dt=0.05,r0=0.02):
    r=r0; mus=np.linspace(mu0,mu1,steps); rs=np.empty(steps)
    for i,m in enumerate(mus): r+=dt*(m*r+l*r**3-r**5)+dt*0.0 ; r=max(r,1e-3); rs[i]=r
    return mus,rs
mf,rf=run(-0.25,0.3,1.0); mb,rb=run(0.3,-0.25,1.0,r0=1.0); ax.plot(mf[::2000],rf[::2000],'r^',ms=3); ax.plot(mb[::2000],rb[::2000],'bv',ms=3)
ax.set_xlabel('control parameter $\\mu$'); ax.set_ylabel('oscillation amplitude $r$'); ax.set_ylim(-0.05,1.3); ax.legend(fontsize=7); sv(fig,'ch27_note_nb3_hopf')
# 12 lift-up
from scipy.linalg import expm
fig,ax=plt.subplots(figsize=(5.2,3.3)); t=np.linspace(0,8,400)
for i,R in enumerate((10,100,1000)):
    A=np.array([[-1,0],[R,-2.]]); G=[np.linalg.norm(expm(A*tt_),2)**2 for tt_ in t]; ax.semilogy(t,G,color='krb'[i],ls=LS[i],label=f'$R={R}$')
ax.semilogy(t,np.exp(-2*t),'c:',label='decay of the slowest eigenmode, $\\mathrm{e}^{-2t}$')
ax.set_xlabel('time $t$'); ax.set_ylabel('energy amplification $\\|\\mathrm{e}^{At}\\|^2$'); ax.legend(fontsize=7); sv(fig,'ch27_note_nb3_liftup')
# 13 scale mixture
fig,ax=plt.subplots(figsize=(5.2,3.3)); z=np.linspace(-9,9,1801); g=np.linspace(-6,6,4001)
for i,s in enumerate((0.0,0.3,0.5)):
    if s==0: pdf=stats.norm.pdf(z); lab='$s=0$ (Gaussian), $F=3$'
    else:
        Z=np.linspace(-7,7,1401); w=stats.norm.pdf(Z); A=np.exp(s*Z); sd=math.exp(s*s); pdf=np.array([sd*np.trapezoid(w*np.exp(-0.5*(u*sd/A)**2)/(np.sqrt(2*np.pi)*A),Z) for u in z]); lab=f'$s={s}$, $F={3*math.exp(4*s*s):.1f}$'
    ax.semilogy(z,pdf,color='krb'[i],ls=LS[i],label=lab)
ax.set_ylim(1e-8,1); ax.set_xlabel('standardised increment $\\delta u/\\sigma$'); ax.set_ylabel('PDF'); ax.legend(fontsize=7); sv(fig,'ch29_note_nb3_nongauss')
# 14 double gyre
A_,om=0.1,2*np.pi/10
def dg(t,X,e):
    x,y=X; s=e*np.sin(om*t); f=s*x*x+(1-2*s)*x; fp=2*s*x+1-2*s
    return np.array([-np.pi*A_*np.sin(np.pi*f)*np.cos(np.pi*y),np.pi*A_*np.cos(np.pi*f)*np.sin(np.pi*y)*fp])
def poin(e,np_=300,dt=0.1):
    ic=np.array([[x0_,y0_] for x0_ in (0.1,0.3,0.5,0.7,0.9,1.1,1.3,1.5,1.7,1.9) for y0_ in (0.15,0.5,0.85)]).T; X=ic.copy(); out=[X.copy()]; t=0.
    for _ in range(np_):
        for _ in range(100):
            k1=dg(t,X,e);k2=dg(t+dt/2,X+dt/2*k1,e);k3=dg(t+dt/2,X+dt/2*k2,e);k4=dg(t+dt,X+dt*k3,e);X=X+dt/6*(k1+2*k2+2*k3+k4);t+=dt
        out.append(X.copy())
    return np.array(out)
fig,ax=plt.subplots(1,2,figsize=(7.5,3.2))
for a,e,l in zip(ax,(0.0,0.25),('(a) steady, $\\epsilon=0$','(b) time-periodic, $\\epsilon=0.25$')):
    o=poin(e,300 if e>0 else 100)
    for j in range(o.shape[2]): a.plot(o[:,0,j],o[:,1,j],'k.',ms=0.8)
    a.set_xlim(0,2); a.set_ylim(0,1); a.set_xlabel('$x$'); a.set_ylabel('$y$'); a.text(0.03,0.9,l,transform=a.transAxes,bbox=dict(fc='w',ec='none',pad=1))
sv(fig,'ch31_note_nb3_doublegyre')
# 15 advection-diffusion
fig,ax=plt.subplots(figsize=(5.2,3.3)); U,D,M0=0.01,1e-5,1.0; xg=np.linspace(-0.1,1.2,800)
for i,tt_ in enumerate((10,50,100)):
    ax.plot(xg,M0/np.sqrt(4*np.pi*D*tt_)*np.exp(-(xg-U*tt_)**2/(4*D*tt_)),color='krb'[i],ls=LS[i],label=f'$t={tt_}$ s, $\\sigma={math.sqrt(2*D*tt_)*1e3:.1f}$ mm')
ax.set_xlabel('$x$ (m)'); ax.set_ylabel('$c(x,t)/M_0$ (1/m)'); ax.legend(fontsize=7); sv(fig,'ch31_note_nb3_adv')
# 16 young / convex
fig,ax=plt.subplots(figsize=(5.2,3.3)); y=np.linspace(0,2,200); ax.plot(y,y**3,'k-',label='$\\phi(y)=y^3$'); a_,b_=0.4,1.8; l=np.linspace(0,1,50); ax.plot(a_+l*(b_-a_),a_**3+l*(b_**3-a_**3),'r--',label='chord'); ax.plot([a_,b_],[a_**3,b_**3],'ro',ms=3)
ax.set_xlabel('$y$'); ax.set_ylabel('$\\phi(y)$'); ax.legend(); sv(fig,'ch20_note_nb3_convex')
