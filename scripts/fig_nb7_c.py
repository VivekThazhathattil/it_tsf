"""nb7 ch28/ch23: acoustic/vortical/entropy modes, entropy at a point, transfer entropy up/down, Markov & homogeneity tests, entropy of p,T,u."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy import stats
rng=np.random.default_rng(5)
# eigenvalues of 2D linearised Euler (gamma=1.4, rho0=1,p0=1,c^2=1.4), U along x; variables (rho,u,v,p)
g=1.4;rho=1.;p0=1.;c=np.sqrt(g*p0/rho);U=0.3*c;k=np.array([1.0,0.5]);
A=lambda k:np.array([[U*k[0],rho*k[0],rho*k[1],0],[0,U*k[0],0,k[0]/rho],[0,0,U*k[0],k[1]/rho],[0,g*p0*k[0],g*p0*k[1],U*k[0]]])
ev=np.linalg.eigvals(A(k));print('eig',np.sort(ev.real),'Uk',U*k[0],'c|k|',c*np.linalg.norm(k),'Uk+-c|k|',U*k[0]+c*np.linalg.norm(k),U*k[0]-c*np.linalg.norm(k),'c',c)
# entropy mode eigenvector: p=0,u=v=0 ; temperature/density link
print('T/T0 fluct for p=0: rho1/rho0=1e-3 -> T1/T0 =',-1e-3,'; acoustic: T1/T0=(g-1)/g p1/p0, with p1/p0=1e-3:',(g-1)/g*1e-3,' rho1/rho0=',1e-3/g)
# snapshots: x-t picture
U=0.3;cc=1.0;xs=np.linspace(-4,6,800);b=lambda x:np.exp(-x**2/0.5)
fig,ax=plt.subplots(1,2,figsize=(7.6,3.1));t=np.linspace(0,4,5)
for sl,st,lab in [(U+cc,'r--','$u+c$'),(U,'k-','$u$'),(U-cc,'b-.','$u-c$')]:ax[0].plot([0,sl*4],[0,4],st,label=lab)
ax[0].set_xlabel('$x$');ax[0].set_ylabel('$t$');ax[0].legend(fontsize=8)
T=3.;ax[1].plot(xs,0.5*b(xs-(U+cc)*T)+0.5*b(xs-(U-cc)*T),'r--',label="pressure $p'$ (two acoustic pulses)");ax[1].plot(xs,b(xs-U*T),'k-',label="$v'$ or $s'$ (one convected pulse)")
ax[1].set_xlabel('$x$ at $t=3$');ax[1].set_ylabel('amplitude (relative)');ax[1].legend(fontsize=7,loc='upper center');ax[1].set_ylim(0,1.45);fig.tight_layout();fs.save(fig,'ch28_note_modes')
print('positions at t=3: acoustic',(U+cc)*T,(U-cc)*T,'convected',U*T)
# entropy at a point with thermal diffusion
x0=0;s0=1.;sd=0.5;tt=np.linspace(-3,8,600)
fig,ax=plt.subplots(figsize=(5.2,3.3))
for kap,st in [(0,'k-'),(0.05,'r--'),(0.2,'b-.')]:
    tc=tt+4;var=sd**2+2*kap*np.maximum(tc,0);amp=s0*sd/np.sqrt(var);ys=amp*np.exp(-(x0-U*tc+1.2*0-(-0.0))**2/(2*var))*(tc>0)+0
    # blob starts at x=-U*4 so it passes x0=0 at tc=4
    xb=-U*4+U*tc;ys=np.where(tc>0,amp*np.exp(-(x0-xb)**2/(2*var)),0);ax.plot(tc,ys,st,label=f'$\\kappa={kap}$');print('kappa',kap,'peak',ys.max())
ax.set_xlabel('time $t$');ax.set_ylabel("entropy fluctuation $s'(0,t)$");ax.legend();fs.save(fig,'ch28_note_entprobe')
# transfer entropy up/down
def te(src,dst,k=8):
    n=len(dst);Y=dst[k:];Yp=np.column_stack([dst[k-j:n-j] for j in range(1,k+1)]);Xp=np.column_stack([src[k-j:n-j] for j in range(1,k+1)])
    r=lambda M:Y-M@np.linalg.lstsq(M,Y,rcond=None)[0]
    return 0.5*np.log2(np.var(r(Yp))/np.var(r(np.hstack([Yp,Xp]))))
def sim(N,eps,d=5,cx=0.6):
    x=np.zeros(N);y=np.zeros(N);ex=rng.standard_normal(N);ey=rng.standard_normal(N)
    for t in range(10,N):
        x[t]=0.9*x[t-1]+0.3*ex[t]+eps*y[t-2];y[t]=0.7*y[t-1]+cx*x[t-d]+0.3*ey[t]
    return x,y
N=60000;eps=[0,0.01,0.02,0.03,0.04];res=[]
for e in eps:
    x,y=sim(N,e);res.append((te(x,y),te(y,x)));print('eps',e,'TE up->down',res[-1][0],'down->up',res[-1][1])
r=np.array(res);bias=8/(N*np.log(2))*0.5*2;print('bias scale ~',8/(2*N*np.log(2)))
x,y=sim(N,0.0);lags=range(1,13)
def te_lag(s,d,L,k=8):
    n=len(d);Y=d[k+L:];Yp=np.column_stack([d[k+L-j:n-j] for j in range(1,k+1)]);Xp=s[k:n-L][:,None]
    Xp=s[k:n-L][:,None]
    rr=lambda M:Y-M@np.linalg.lstsq(M,Y,rcond=None)[0];return 0.5*np.log2(np.var(rr(Yp[:len(Y)]))/np.var(rr(np.hstack([Yp,Xp]))))
tl=[te_lag(x,y,L-1) for L in lags]
print('TE vs lag',np.round(tl,4))
fig,ax=plt.subplots(1,2,figsize=(7.4,3));ax[0].plot(eps,r[:,0],'ko-',ms=3,label='upstream $\\to$ downstream');ax[0].plot(eps,r[:,1],'rs--',ms=3,label='downstream $\\to$ upstream')
ax[0].set_xlabel('upstream feedback strength $\\epsilon$');ax[0].set_ylabel('transfer entropy (bit)');ax[0].legend(fontsize=7.5)
ax[1].plot([L-1 for L in lags],tl,'bo-',ms=3);ax[1].set_xlabel('delay $\\ell$ (samples)');ax[1].set_ylabel('TE up$\\to$down (bit)');fig.tight_layout();fs.save(fig,'ch23_note_te')
# Markov / homogeneity
N=20000;e=rng.standard_normal(N+2);a1=np.zeros(N);a2=np.zeros(N)
for t in range(2,N):a1[t]=0.8*a1[t-1]+e[t];a2[t]=0.5*a2[t-1]+0.3*a2[t-2]+e[t]
def pacf2(x):
    c=lambda l:np.mean(x[l:]*x[:len(x)-l]);r1=c(1)/c(0);r2=c(2)/c(0);return (r2-r1**2)/(1-r1**2)
print('lag-2 partial corr AR1',pacf2(a1),'AR2',pacf2(a2),'band',1.96/np.sqrt(N),'theory AR2 phi2=0.3')
# drift: a(t) from 0.9 to 0.5
d=np.zeros(N);at=np.linspace(0.9,0.5,N)
for t in range(1,N):d[t]=at[t]*d[t-1]+e[t]
w=2000;est=lambda x:[np.sum(x[i+1:i+w]*x[i:i+w-1])/np.sum(x[i:i+w-1]**2) for i in range(0,N-w,w)]
ed=est(d);eh=est(a1);print('rolling a hom',np.round(eh,3),'drift',np.round(ed,3),'se',np.sqrt((1-0.64)/w))
fig,ax=plt.subplots(1,2,figsize=(7.4,3));ax[0].bar([0,1],[pacf2(a1),pacf2(a2)],color=['0.6','r'],width=0.5);ax[0].axhspan(-1.96/np.sqrt(N),1.96/np.sqrt(N),color='b',alpha=0.15)
ax[0].set_xticks([0,1]);ax[0].set_xticklabels(['Markov AR(1)','AR(2)']);ax[0].set_ylabel('lag-2 partial correlation')
xt=np.arange(len(eh));ax[1].plot(xt,eh,'ko-',ms=3,label='homogeneous, $a=0.8$');ax[1].plot(xt,ed,'rs--',ms=3,label='drifting $a$: 0.9 to 0.5');ax[1].set_xlabel('window number (2000 samples each)');ax[1].set_ylabel('estimated one-step coefficient');ax[1].legend(fontsize=7.5);fig.tight_layout();fs.save(fig,'ch23_note_markov')
# entropy of standardised signals
xg=np.linspace(-12,12,200001);dx=xg[1]-xg[0]
def hent(pdf):
    p=pdf(xg);m=p>0;return -np.sum(p[m]*np.log2(p[m]))*dx
kk=3;sc=np.sqrt(2*kk)
pg=lambda x:stats.norm.pdf(x);pl=lambda x:stats.laplace.pdf(x,scale=1/np.sqrt(2));pc=lambda x:stats.chi2.pdf(-(x*sc)+kk,kk)*sc
for n,f in [('gauss',pg),('laplace',pl),('-chi2_3',pc)]:print(n,'h bits',hent(f),'mean',np.sum(xg*f(xg))*dx,'var',np.sum(xg**2*f(xg))*dx)
print('gauss closed',0.5*np.log2(2*np.pi*np.e),'laplace closed',np.log2(2*np.e/np.sqrt(2)),'unit change 100x',np.log2(100))
xp=np.linspace(-6,6,600);fig,ax=plt.subplots(figsize=(5.2,3.3))
ax.semilogy(xp,pg(xp),'k-',label='velocity-like: Gaussian');ax.semilogy(xp,pl(xp),'r--',label='scalar-like: exponential tails');ax.semilogy(xp,pc(xp)+1e-12,'b-.',label='pressure-like: skewed, vortex cores')
ax.set_ylim(1e-5,1);ax.set_xlim(-6,6);ax.set_xlabel('standardised value $(q-\\langle q\\rangle)/\\sigma_q$');ax.set_ylabel('PDF');ax.legend(fontsize=7.5,loc='lower center');fs.save(fig,'ch23_note_ent3')
