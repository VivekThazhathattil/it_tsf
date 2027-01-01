"""Verification numbers for notes/onenote/r2e.tex, chapter 23 (round 2, batch e)."""
import numpy as np, math, itertools, time
from scipy import integrate, linalg, special
rng=np.random.default_rng(23)
np.set_printoptions(precision=4,suppress=True)
print('--1 Lyapunov spectrum of Lorenz, Kaplan-Yorke')
sg,rh,bt=10.,28.,8/3
def F(u): x,y,z=u; return np.array([sg*(y-x),x*(rh-z)-y,x*y-bt*z])
def J(u): x,y,z=u; return np.array([[-sg,sg,0],[rh-z,-1,-x],[y,x,-bt]])
def rk(u,Q,dt):
    def g(s):
        u_=s[:3]; Q_=s[3:].reshape(3,3); return np.concatenate([F(u_),(J(u_)@Q_).ravel()])
    s=np.concatenate([u,Q.ravel()]); k1=g(s);k2=g(s+dt/2*k1);k3=g(s+dt/2*k2);k4=g(s+dt*k3); s=s+dt/6*(k1+2*k2+2*k3+k4); return s[:3],s[3:].reshape(3,3)
u=np.array([1.,1.,20.]); Q=np.eye(3); dt=0.005
for _ in range(4000): u,Q=rk(u,Q,dt); 
Q=np.eye(3); acc=np.zeros(3); steps=0
t0=time.time()
for it in range(400000):
    u,Q=rk(u,Q,dt)
    if it%10==9:
        Q,R=np.linalg.qr(Q); acc+=np.log(np.abs(np.diag(R))); 
T=400000*dt; lam=acc/T; print('lambda',lam,'sum',lam.sum(),'theory sum',-(sg+1+bt),'time',time.time()-t0)
DKY=2+(lam[0]+lam[1])/abs(lam[2]); print('D_KY',DKY,'Lyapunov time',1/lam[0])
print('--2 HMM')
A=np.array([[0.95,0.05],[0.10,0.90]]); B=np.array([[0.9,0.1],[0.3,0.7]]); pi=np.array([0.5,0.5]) # B[state, obs], obs 0=low,1=high
obs=[0,0,1,1,1,0,1,1]
alpha=pi*B[:,obs[0]]; c=[alpha.sum()]; alpha/=c[0]; filt=[alpha.copy()]; ll=math.log(c[0])
for o in obs[1:]:
    alpha=(alpha@A)*B[:,o]; s=alpha.sum(); ll+=math.log(s); alpha/=s; filt.append(alpha.copy())
print('loglik',ll,'lik',math.exp(ll)); print('filtered P(T)',[round(f[1],3) for f in filt])
# brute force
tot=0;best=(0,None)
for path in itertools.product((0,1),repeat=len(obs)):
    p=pi[path[0]]*B[path[0],obs[0]]
    for t in range(1,len(obs)): p*=A[path[t-1],path[t]]*B[path[t],obs[t]]
    tot+=p
    if p>best[0]: best=(p,path)
print('brute lik',tot,'best path',best)
# Viterbi
d=np.log(pi)+np.log(B[:,obs[0]]); bp=[]
for o in obs[1:]:
    cand=d[:,None]+np.log(A); bp.append(cand.argmax(0)); d=cand.max(0)+np.log(B[:,o])
path=[int(d.argmax())]
for b in reversed(bp): path.append(int(b[path[-1]]))
print('viterbi',path[::-1],'logp',d.max(),math.exp(d.max()))
# smoothing
beta=[np.ones(2)]
for o in reversed(obs[1:]): b=A@(B[:,o]*beta[0]); beta.insert(0,b/b.sum())
post=[ (f*b)/(f*b).sum() for f,b in zip(filt,beta)]; print('smoothed P(T)',[round(p[1],3) for p in post])
print('stationary of A',linalg.null_space((A.T-np.eye(2)))[:,0]/linalg.null_space((A.T-np.eye(2)))[:,0].sum())
print('--3 Kramers')
V=lambda x: x**4/4-x**2/2
a_,b_=-1.,0.
for D in (0.05,0.08,0.12):
    inner=lambda y: integrate.quad(lambda z: math.exp(-(V(z)-V(a_))/D),-6,y,limit=200)[0]
    # MFPT from a to b (barrier top): tau = (1/D) int_a^b e^{V(y)/D} int_-inf^y e^{-V(z)/D} dz dy
    tau=integrate.quad(lambda y: math.exp((V(y)-V(a_))/D)*inner(y),a_,b_,limit=200)[0]/D
    rK=math.sqrt(2*1)/(2*math.pi)*math.exp(-0.25/D)
    print('D',D,'tau(a->top)',tau,'2*tau',2*tau,'1/rK',1/rK,'ratio',2*tau*rK)
D=0.12; dt=0.005; ntr=400; ts=[]
for _ in range(ntr):
    x=-1.0;t=0
    while x<0.0:
        x+= -(x**3-x)*dt+math.sqrt(2*D*dt)*rng.normal(); t+=dt
        if t>2e4: break
    ts.append(t)
print('sim D=0.12 mean tau to top',np.mean(ts),'+-',np.std(ts)/math.sqrt(ntr))
print('--4 topological entropy')
def laps(r,n,M=4*10**6):
    x=np.linspace(0,1,M)
    for _ in range(n): x=r*x*(1-x)
    dx=np.diff(x); s=np.sign(dx); s=s[s!=0]; return int(np.sum(s[1:]!=s[:-1])+1)
for r in (4.0,3.8,1+math.sqrt(8)+1e-9):
    L=[laps(r,n) for n in range(1,11)]; print('r',r,'laps',L,'growth',[round(math.log(L[i+1]/L[i]),3) for i in range(len(L)-1)])
    print('  exp growth last2', math.log(L[-1]/L[-3])/2)
def lyap(r,N=10**6):
    x=0.3;s=0
    for i in range(1000): x=r*x*(1-x)
    for i in range(N): x=r*x*(1-x); s+=math.log(abs(r*(1-2*x)))
    return s/N
for r in (3.8,4.0,1+math.sqrt(8)): print('lyap',r,lyap(r))
print('golden ln',math.log((1+5**.5)/2))
print('--5 chaotic advection (alternating sine flow)')
def adv(a,N=800,g=60):
    xs=(np.arange(g)+0.5)/g; X,Y=np.meshgrid(xs,xs); x=X.ravel();y=Y.ravel()
    # tangent map: x'=x+a sin(2pi y); y'=y+a sin(2pi x')
    v=np.zeros((len(x),2)); v[:,0]=1; acc=np.zeros(len(x)); 
    for n in range(N):
        xn=(x+a*np.sin(2*np.pi*y)); yn=(y+a*np.sin(2*np.pi*xn))
        Jm=np.zeros((len(x),2,2)); 
        c1=2*np.pi*a*np.cos(2*np.pi*y); c2=2*np.pi*a*np.cos(2*np.pi*xn)
        # dx'/dx=1, dx'/dy=c1 ; dy'/dx=c2*1, dy'/dy=1+c2*c1
        v0=v[:,0]+c1*v[:,1]; v1=c2*v0+v[:,1]
        nr=np.hypot(v0,v1); acc+=np.log(nr); v=np.stack([v0/nr,v1/nr],1)
        x=xn%1; y=yn%1
    lam=acc/N; return lam
for a in (0.05,0.1,0.15,0.25,0.5,1.0):
    lam=adv(a); print('a',a,'frac lam>0.05',np.mean(lam>0.05),'mean lam',lam.mean(),'max',lam.max())
print('--6 circle map')
def W(Om,K,N=3000,burn=1000):
    th=0.0; 
    for n in range(burn): th=th+Om-K/(2*np.pi)*np.sin(2*np.pi*th)
    th0=th
    for n in range(N): th=th+Om-K/(2*np.pi)*np.sin(2*np.pi*th)
    return (th-th0)/N
for K in (0.5,1.0):
    Om=np.linspace(0,1,4001); w=np.array([W(o,K) for o in Om])
    locked=np.zeros(len(Om),bool)
    for q in range(1,13):
        for p in range(0,q+1):
            locked|=np.abs(w-p/q)<2e-3/ q   # plateau test
    print('K',K,'locked fraction (q<=12,tol)',locked.mean())
    w11=np.abs(w-1)<1e-3; w00=np.abs(w)<1e-3; print(' width of 0:1 tongue',(Om[w00].max() if w00.any() else 0), 'theory K/2pi',K/(2*np.pi))
Om=np.linspace(0,0.3,3001)
for K in (0.5,1.0):
    w=np.array([W(o,K,N=4000,burn=2000) for o in Om]); idx=np.where(np.abs(w)<2e-4)[0]; print('K',K,'tongue 0:1 half-width',Om[idx].max(),'theory',K/(2*np.pi))
print('--7 type-I intermittency')
rc=1+math.sqrt(8)
def mean_lam(eps,Nt=4*10**7):
    r=rc-eps if False else rc-eps
    x=0.5; lens=[]; cur=0; thr=0.02
    # laminar: |x_{n+3}-x_n|<thr (tracking by iterating f^3 map)
    f3=lambda x: (lambda y:(lambda z: r*z*(1-z))(r*y*(1-y)))(r*x*(1-x))
    Ntr=Nt
    inl=False; cnt=0; tot=0; nl=0
    xn=x
    for i in range(1000): xn=r*xn*(1-xn)
    seq=np.empty(3*10**6)
    return None
def run(eps,Nn=3*10**6):
    r=rc-eps; x=0.3
    for i in range(2000): x=r*x*(1-x)
    xs=np.empty(Nn)
    for i in range(Nn): x=r*x*(1-x); xs[i]=x
    d=np.abs(xs[3:]-xs[:-3]); lam=d<0.03
    # laminar run lengths (in steps)
    ch=np.diff(np.concatenate([[0],lam.view(np.int8),[0]])); st=np.where(ch==1)[0]; en=np.where(ch==-1)[0]; L=en-st
    return L.mean(), len(L)
res=[]
for eps in (1e-2,3e-3,1e-3,3e-4,1e-4):
    m,nl=run(eps); res.append((eps,m,nl)); print('eps',eps,'mean laminar length',m,'n',nl)
e=np.array([r_[0] for r_ in res]);m=np.array([r_[1] for r_ in res]); print('slope',np.polyfit(np.log(e),np.log(m),1))
print('--8 Melnikov')
om=1.0
x0d=lambda t: -math.sqrt(2)/math.cosh(t)*math.tanh(t)
I1=integrate.quad(lambda t: x0d(t)**2,-40,40,limit=400)[0]; print('int xdot^2',I1,4/3)
for om in (0.5,1.0,2.0):
    # int xdot cos(om (t+t0)) dt = -sin(om t0) * int xdot sin(om t) dt ... compute amplitude
    A_=integrate.quad(lambda t: x0d(t)*math.sin(om*t),-60,60,limit=800)[0]
    amp=abs(A_); th=math.sqrt(2)*math.pi*om/math.cosh(math.pi*om/2); print('om',om,'amp numeric',amp,'theory',th,'threshold gamma/delta',(4/3)/amp)
# section 9 (echo-state forecast) is in scripts/r2e_esn_lorenz.py
