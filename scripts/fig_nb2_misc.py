import numpy as np, sys
sys.path.insert(0,'scripts')
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp, quad
from scipy.special import eval_hermite, factorial
rng=np.random.default_rng(7)
LS=fs.LS
# ===== 1. box counting
def boxcount(P,eps):
    q=np.floor((P+1e-9)/eps).astype(np.int64); 
    if q.ndim==1: q=q[:,None]
    return len(np.unique(q,axis=0))
line=np.sort(rng.random(400000))
# Cantor set (ternary digits 0/2), level 12 points
dig=rng.integers(0,2,(400000,14))*2; cant=(dig/3.0**np.arange(1,15)).sum(1)
# Koch curve via IFS random iteration
a=np.array([[0,0],[1/3,0],[0.5,np.sqrt(3)/6],[2/3,0]])
def koch(n):
    P=np.zeros(2); out=np.empty((n,2)); 
    sc=1/3; ang=[0,np.pi/3,-np.pi/3,0]; 
    for i in range(n):
        k=rng.integers(0,4); 
        if k==0: P=P/3
        elif k==1: R=np.array([[np.cos(np.pi/3),-np.sin(np.pi/3)],[np.sin(np.pi/3),np.cos(np.pi/3)]]); P=R@P/3+np.array([1/3,0])
        elif k==2: R=np.array([[np.cos(-np.pi/3),-np.sin(-np.pi/3)],[np.sin(-np.pi/3),np.cos(-np.pi/3)]]); P=R@P/3+np.array([0.5,np.sqrt(3)/6])
        else: P=P/3+np.array([2/3,0])
        out[i]=P
    return out[50:]
kc=koch(300000)
sol=solve_ivp(lambda t,s:[10*(s[1]-s[0]),s[0]*(28-s[2])-s[1],s[0]*s[1]-8/3*s[2]],[0,2500],[1,1,1],t_eval=np.arange(20,2500,0.005),rtol=1e-9,atol=1e-11)
lor=sol.y.T; print('lorenz pts',len(lor))
eps=3.0**-np.arange(1,10)
fig,ax=plt.subplots(1,2,figsize=(9.5,3.5))
res={}
for name,P,col,ls,rng_ in [('line segment',line,'k','-',(1,9)),('Cantor set',cant,'r','--',(1,8)),('Koch curve',kc,'b','-.',(3,7))]:
    N=np.array([boxcount(P,e) for e in eps]); x=np.log2(1/eps)/np.log2(3.0); sel=(x>=rng_[0])&(x<=rng_[1]); s=np.polyfit(x[sel],np.log(N[sel])/np.log(3.0),1)[0]; res[name]=s; print(name,N)
    ax[0].plot(x,np.log(N)/np.log(3.0),color=col,ls=ls,marker='o',ms=3,label=f'{name}: slope {s:.3f}')
print(res)
epsL=np.array([40,20,10,5,2.5,1.25,0.625,0.3125,0.15625]); NL=np.array([boxcount(lor,e) for e in epsL]); xL=np.log2(1/epsL)
print('lorenz N',NL)
ax[0].set_xlabel('$\\log_3(1/\\varepsilon)$'); ax[0].set_ylabel('$\\log_3 N(\\varepsilon)$'); ax[0].legend(loc='upper left')
sl=np.diff(np.log2(NL))/np.diff(xL); print('Lorenz local slopes',sl)
ax[1].plot(xL,np.log2(NL),'k-o',ms=3,label='Lorenz $r=28$'); 
ax[1].plot(xL,np.log2(NL[4])+2.0*(xL-xL[4]),'r--',label='slope 2'); ax[1].plot(xL,np.log2(NL[4])+3.0*(xL-xL[4]),'b-.',label='slope 3')
ax[1].set_xlabel('$\\log_2(1/\\varepsilon)$'); ax[1].set_ylabel('$\\log_2 N(\\varepsilon)$'); ax[1].legend(loc='upper left')
fs.save(fig,'ch23_note_boxcount',source_data=['generated point sets'],params=dict(npts='4e5 each, Lorenz 4.9e5 pts'))
# ===== 2. multifractal binomial cascade
p=0.7
q=np.linspace(-6,6,241); tau=-np.log2(p**q+(1-p)**q)
alpha=-(p**q*np.log2(p)+(1-p)**q*np.log2(1-p))/(p**q+(1-p)**q)*(-1)*(-1)
alpha=(p**q*np.log2(p)+(1-p)**q*np.log2(1-p))/(p**q+(1-p)**q)*(-1)
f=q*alpha-tau
# numeric check with level-16 cascade partition function
n=16; w=np.array([1.0])
for _ in range(n): w=np.concatenate([w*p,w*(1-p)])
print('sum w',w.sum())
chk=[]
for qq in [-2,0,2,4]:
    # tau from scaling of sum over boxes at levels 8..14
    Zs=[]
    for lev in range(6,15):
        m=w.reshape(2**lev,-1).sum(1); Zs.append(np.log2((m**qq).sum()))
    sl=np.polyfit(np.arange(6,15),Zs,1)[0]   # = -tau(q)... Z ~ 2^{-tau lev}? sum mu^q ~ eps^{tau}, eps=2^-lev => Z=-tau*lev
    chk.append((qq,-sl, -np.log2(p**qq+(1-p)**qq)))
print('tau check',chk)
print('alpha_min,max',alpha.min(),alpha.max(),'f max',f.max(),'-log2(p),-log2(1-p)',-np.log2(p),-np.log2(1-p))
fig,ax=plt.subplots(1,2,figsize=(9,3.4))
ax[0].plot(q,tau,'k'); ax[0].plot(q,(q-1)*1.0,'r--',label='monofractal line, $D=1$'); ax[0].set_xlabel('$q$'); ax[0].set_ylabel('$\\tau(q)$'); ax[0].legend(loc='upper left')
ax[1].plot(alpha,f,'k'); ax[1].plot([0,1.2],[0,1.2],'r--',lw=0.8); ax[1].set_xlabel('$\\alpha$'); ax[1].set_ylabel('$f(\\alpha)$'); 
ax[1].set_xlim(0,2); ax[1].set_ylim(0,1.1)
fs.save(fig,'ch29_note_multifractal',source_data=['analytic binomial cascade'],params=dict(p=p))
# ===== 3. Hermite
x=np.linspace(-4,4,600)
fig,ax=plt.subplots(1,2,figsize=(9.5,3.4))
for n in range(6):
    ax[0].plot(x,eval_hermite(n,x),color=fs.C['krbcmg'[n]],ls=LS[n],label=f'$H_{n}$')
    psi=eval_hermite(n,x)*np.exp(-x**2/2)/np.sqrt(2.0**n*factorial(n)*np.sqrt(np.pi))
    ax[1].plot(x,psi,color=fs.C['krbcmg'[n]],ls=LS[n],label=f'$n={n}$')
ax[0].set_ylim(-40,70); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$H_n(x)$'); ax[0].legend(ncol=6,loc='upper center',columnspacing=0.8,handlelength=1.5)
ax[1].set_xlabel('$x$'); ax[1].set_ylabel('Hermite function $\\psi_n(x)$'); ax[1].set_ylim(-0.9,1.3); ax[1].legend(ncol=3,loc='upper center',columnspacing=0.8,handlelength=1.5)
fs.save(fig,'ch20_note_hermite',source_data=['scipy.special.eval_hermite'],params={})
G=np.array([[quad(lambda t:eval_hermite(m,t)*eval_hermite(n,t)*np.exp(-t*t),-np.inf,np.inf)[0] for n in range(5)] for m in range(5)])
print(np.round(G,4)); print('2^n n! sqrt(pi):',[2**n*factorial(n)*np.sqrt(np.pi) for n in range(5)])
xx,tt=0.7,0.3; print('gen fn',np.exp(2*xx*tt-tt*tt),sum(tt**n*eval_hermite(n,xx)/factorial(n) for n in range(30)))
print('gaussian int',quad(lambda t:np.exp(-t*t),-np.inf,np.inf)[0],np.sqrt(np.pi))
# ===== 4. uniform integrability
Ks=np.logspace(0,3,60); ns=np.unique(np.logspace(0,8,400).astype(float))
def tail_X(K): # X_n=n on [0,1/n]: E[X;X>K] = 1 for n>K
    return 1.0 if ns.max()>K else 0.0
def tail_Y(K): # Y_n=sqrt n on [0,1/n]: E[Y;Y>K]=n^{-1/2} for n>K^2
    nn=ns[ns>K**2]; return (nn**-0.5).max() if len(nn) else 0.0
fig,ax=plt.subplots(figsize=(4.8,3.3))
ax.loglog(Ks,[tail_X(K) for K in Ks],'k',label='$X_n=n$ on $[0,1/n]$ (not UI)'); ax.loglog(Ks,[tail_Y(K) for K in Ks],'r--',label='$Y_n=\\sqrt{n}$ on $[0,1/n]$ (UI)')
ax.set_xlabel('cut-off $K$'); ax.set_ylabel('worst-case tail mean'); ax.legend(loc='lower left'); ax.set_ylim(1e-3,3)
fs.save(fig,'ch20_note_ui',source_data=['analytic'],params={})
# ===== 5. Bayes time delay
N=400; a_=0.9; sig_x=1.0
def ar(N,a_):
    e=rng.standard_normal(N+2000)*np.sqrt(1-a_*a_); x=np.zeros(N+2000)
    for i in range(1,N+2000): x[i]=a_*x[i-1]+e[i]
    return x[2000:]
tau0=7; xs=ar(N+60,a_)
taus=np.arange(0,21)
fig,ax=plt.subplots(1,2,figsize=(9.5,3.4)); out=[]
for k,(sn,col,ls) in enumerate([(0.5,'k','-'),(2.0,'r','--'),(5.0,'b','-.')]):
    y=xs[30-tau0:30-tau0+N]+sn*rng.standard_normal(N)   # y_t=x_{t-tau0}
    ll=np.array([-0.5/sn**2*np.sum((y-xs[30-t:30-t+N])**2) for t in taus]); post=np.exp(ll-ll.max()); post/=post.sum()
    cc=np.array([np.mean(y*xs[30-t:30-t+N]) for t in taus]); 
    m=(taus*post).sum(); sd=np.sqrt(((taus-m)**2*post).sum())
    out.append((sn,taus[post.argmax()],post.max(),m,sd,taus[cc.argmax()]))
    ax[0].plot(taus,post,color=col,ls=ls,marker='o',ms=3,label=f'$\\sigma_n={sn}$')
print('delay results (sn, MAP, post(MAP), mean, sd, argmax corr):',out)
ax[0].set_xlabel('candidate delay $\\tau$ (samples)'); ax[0].set_ylabel('posterior $P(\\tau\\mid\\mathrm{data})$'); ax[0].legend()
# few samples
for k,(Nn,col,ls) in enumerate([(400,'k','-'),(50,'r','--'),(12,'b','-.')]):
    sn=2.0; xx_=xs[30-tau0:30-tau0+Nn]; y=xx_+sn*rng.standard_normal(Nn)
    ll=np.array([-0.5/sn**2*np.sum((y-xs[30-t:30-t+Nn])**2) for t in taus]); post=np.exp(ll-ll.max()); post/=post.sum()
    ax[1].plot(taus,post,color=col,ls=ls,marker='o',ms=3,label=f'$N={Nn}$'); print('N',Nn,'MAP',taus[post.argmax()],post.max())
ax[1].set_xlabel('candidate delay $\\tau$ (samples)'); ax[1].set_ylabel('posterior $P(\\tau\\mid\\mathrm{data})$'); ax[1].legend()
fs.save(fig,'ch22_note_delay',source_data=['synthetic AR(1) signal, seed 7'],params=dict(tau0=tau0,a=a_))
# ===== 6. chaotic advection
def vel(x,y,t,eps,om):
    X=x+eps*np.sin(om*t)
    return -np.sin(X)*np.cos(y)*0+(-np.sin(X)*np.cos(y))*0, 0  # placeholder
def uv(x,y,t,eps,om):
    X=x+eps*np.sin(om*t)
    # psi = sin(X) sin(y): u=-psi_y, v=psi_x
    return -np.sin(X)*np.cos(y), np.cos(X)*np.sin(y)
def adv(P,eps,om,nper,sub=100):
    T=2*np.pi/om; dt=T/sub; x,y=P[:,0].copy(),P[:,1].copy(); pts=[]; t=0
    for p in range(nper):
        for s in range(sub):
            k1=uv(x,y,t,eps,om); k2=uv(x+dt/2*k1[0],y+dt/2*k1[1],t+dt/2,eps,om); k3=uv(x+dt/2*k2[0],y+dt/2*k2[1],t+dt/2,eps,om); k4=uv(x+dt*k3[0],y+dt*k3[1],t+dt,eps,om)
            x=x+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); y=y+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]); t+=dt
        pts.append(np.stack([x,y],1))
    return np.array(pts)
om=2.0; P0=np.stack([rng.uniform(0.3,2*np.pi-0.3,120),rng.uniform(0.2,np.pi-0.2,120)],1)
fig,ax=plt.subplots(1,2,figsize=(9.5,3.3)); lyap={}
for k,eps in enumerate([0.0,0.6]):
    pts=adv(P0,eps,om,300)
    for j in range(pts.shape[1]):
        xs_=np.mod(pts[:,j,0]+np.pi,2*np.pi)-np.pi*0-np.pi*0; ax[k].plot(np.mod(pts[:,j,0],2*np.pi),np.mod(pts[:,j,1],2*np.pi),'.',ms=0.8,color='kr'[k])
    ax[k].set_xlabel('$x$'); ax[k].set_ylabel('$y$'); ax[k].set_xlim(0,2*np.pi); ax[k].set_ylim(0,np.pi)
    # FTLE via finite-difference deviation
    d0=1e-8; A=P0.copy(); B=P0+np.array([d0,0]); acc=np.zeros(len(P0)); T=2*np.pi/om; t0=0
    for it in range(60):
        # advance both one period, starting at phase t0 (=0 mod T, periodic so ok)
        a1=adv(A,eps,om,1)[0]; b1=adv(B,eps,om,1)[0]; d=np.linalg.norm(b1-a1,axis=1); acc+=np.log(d/d0)
        A=a1; B=a1+(b1-a1)/d[:,None]*d0
    lam=acc/(60*T); lyap[eps]=lam; print('eps',eps,'FTLE mean',lam.mean(),'max',lam.max(),'min',lam.min())
fs.save(fig,'ch31_note_chaoticadv',source_data=['RK4 tracer integration'],params=dict(omega=om,eps=[0,0.6]))
