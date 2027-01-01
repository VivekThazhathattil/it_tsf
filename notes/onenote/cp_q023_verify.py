import numpy as np, sympy as sp
np.set_printoptions(precision=5)
th=np.linspace(0,np.pi,2001)
# Q383: 2D FTCS stability; d-dim
def maxG(rx,ry):
    X,Y=np.meshgrid(th,th); return np.abs(1-4*rx*np.sin(X/2)**2-4*ry*np.sin(Y/2)**2).max()
print('2D FTCS rx+ry=.5',maxG(.25,.25),' .51',maxG(.26,.25))
# Q385: refinement, u=exp(-pi^2 a t) sin(pi x), alpha=1,T=0.1
def ftcs(N,r,T=0.1):
    dx=1/N; dt=r*dx**2; n=int(round(T/dt)); dt=T/n; r=dt/dx**2
    x=np.linspace(0,1,N+1); u=np.sin(np.pi*x)
    for _ in range(n): u[1:-1]+=r*(u[2:]-2*u[1:-1]+u[:-2])
    return np.abs(u-np.exp(-np.pi**2*T)*np.sin(np.pi*x)).max()
for r in (0.4,1/6):
    E=[ftcs(N,r) for N in (10,20,40,80)]
    print('r',r,'E',E,'orders',np.log2(np.array(E[:-1])/np.array(E[1:])))
# fixed small dt: order in dt
# Q384/386: modified eq FTCS
a=1;dx=0.1
for r in (0.1,1/6,0.4):
    dt=r*dx**2; k=2.0; t_=k*dx
    G=1-4*r*np.sin(t_/2)**2; lam=np.log(G)/dt
    mu=a*dx**2/12-a**2*dt/2
    print('FTCS r',r,'lam_num',lam,'mod',-a*k**2+mu*k**4,'exact',-a*k**2)
print('G sign: r=.3 G(pi)=',1-4*.3,' r=.2',1-4*.2)
# Q389/Q395/Q399 BE
for r,s2 in ((0.5,0.3),(5,1),(100,1)):
    x=4*r*s2; print('BE xi',1/(1+x),'>= exp(-x)',np.exp(-x))
dx=0.05;dt=0.001;a=1;k=3.0;r=a*dt/dx**2
xi=1/(1+4*r*np.sin(k*dx/2)**2); print('BE lam',np.log(xi)/dt,'mod',-a*k**2+(a*dx**2/12+a**2*dt/2)*k**4)
# Q392 SPD, Q393 Jacobi
N=20;r=3.0
A=(1+2*r)*np.eye(N-1)-r*np.eye(N-1,k=1)-r*np.eye(N-1,k=-1)
ev=np.linalg.eigvalsh(A); j=np.arange(1,N)
print('A eig match',np.allclose(ev,np.sort(1+4*r*np.sin(j*np.pi/2/N)**2)),'min eig',ev.min(),'cond',ev.max()/ev.min())
n=30
for r in (0.1,1,10,100):
    T1=np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1); I=np.eye(n)
    A2=(1+4*r)*np.eye(n*n)-r*(np.kron(T1,I)+np.kron(I,T1))
    D=np.diag(A2); J=np.eye(n*n)-A2/D[:,None]
    rho=max(abs(np.linalg.eigvals(J[:0] if False else J))) if n<=12 else None
    # analytic via eigen of T1
    lam=2*np.cos(np.pi*np.arange(1,n+1)/(n+1)); rho=r*(lam[:,None]+lam[None,:]).max()/(1+4*r)
    c=np.linalg.cond(A2); print('2D r',r,'Jacobi rho',rho,'4r/(1+4r)',4*r/(1+4*r),'cond',c,'1+8r',1+8*r)
# Q391/402 truncation
x,t,al,dx,dt,k=sp.symbols('x t alpha dx dt k',positive=True)
u=lambda X,T: sp.exp(-al*k**2*T)*sp.sin(k*X)
d2=lambda T:(u(x+dx,T)-2*u(x,T)+u(x-dx,T))/dx**2
# BE about t+dt (shift: evaluate at t)
tauBE=(u(x,t+dt)-u(x,t))/dt-al*d2(t+dt)
tauCN=(u(x,t+dt)-u(x,t))/dt-al/2*(d2(t)+d2(t+dt))
ut=sp.diff(u(x,t),t);utt=sp.diff(u(x,t),t,2);uxxxx=sp.diff(u(x,t),x,4);uttt=sp.diff(u(x,t),t,3)
pBE=(-dt/2*utt-al*dx**2/12*uxxxx)
pCN=(-dt**2/12*uttt-al*dx**2/12*uxxxx)
# BE residual: compare at (x,t+dt)? use numeric
vals={x:0.7,t:0.3,al:1.0,k:1.5}
for h in (0.02,0.01,0.005):
    eBE=tauBE.subs(vals).subs({dx:h,dt:h**2*2}).evalf()
    eCN=tauCN.subs(vals).subs({dx:h,dt:h**2*2}).evalf()
    print('h',h,'tauBE',eBE,'tauCN',eCN)
for h in (0.02,0.01):
    dtv=h**2*2
    print(' BE pred(at t+dt approx t)',pBE.subs(vals).subs({dx:h,dt:dtv}).evalf(),'CN pred',pCN.subs(vals).subs({dx:h,dt:dtv}).evalf())
# Q396 Jacobian check
def F(un,u,r): 
    up=np.r_[0,u,0]; return u-un-r*(up[2:]**3-2*u**3+up[:-2]**3)
def Jac(u,r):
    n=len(u);J=np.diag(1+6*r*u**2)
    for i in range(n-1): J[i,i+1]=-3*r*u[i+1]**2; J[i+1,i]=-3*r*u[i]**2
    return J
rng=np.random.default_rng(0);u=rng.random(8);un=rng.random(8);r=0.7
Jn=np.array([(F(un,u+1e-6*e,r)-F(un,u-1e-6*e,r))/2e-6 for e in np.eye(8)]).T
print('Jacobian ok',np.abs(Jn-Jac(u,r)).max())
# Q398: dt->inf Dirichlet 0 and 1
N=20;L=np.diag(-2*np.ones(N-1))+np.diag(np.ones(N-2),1)+np.diag(np.ones(N-2),-1)
un=np.zeros(N-1);b=np.zeros(N-1);b[-1]=1
for r in (1,1e3,1e8):
    un=np.linalg.solve(np.eye(N-1)-r*L, np.zeros(N-1)+r*b); print('r',r,'u max err vs linear',np.abs(un-np.arange(1,N)/N).max())
# Q400 adaptive BTCS
N=50;dx=1/N;xg=np.linspace(0,1,N+1)[1:-1];Lh=(np.diag(-2*np.ones(N-1))+np.diag(np.ones(N-2),1)+np.diag(np.ones(N-2),-1))/dx**2
u=np.sin(np.pi*xg)+0.5*np.sin(7*np.pi*xg);tt=0;dtn=1e-6;s=0.9;tol=1e-4;acc=rej=0;I=np.eye(N-1)
step=lambda u,h:np.linalg.solve(I-h*Lh,u)
dts=[]
while tt<0.5:
    dtn=min(dtn,0.5-tt);u1=step(u,dtn);u2=step(step(u,dtn/2),dtn/2)
    E=np.sqrt(np.mean(((u2-u1)/(1e-6+tol*np.abs(u2)))**2))
    if E<=1: tt+=dtn;u=u2;acc+=1;dts.append(dtn)
    else: rej+=1
    dtn*=min(5,max(0.2,s*E**-0.5)) if E>0 else 5
ex=np.exp(-np.pi**2*0.5)*np.sin(np.pi*xg)+0.5*np.exp(-49*np.pi**2*0.5)*np.sin(7*np.pi*xg)
print('adaptive acc',acc,'rej',rej,'dt first',dts[0],'dt last',dts[-1],'err',np.abs(u-ex).max(),'dt fixed equiv steps',0.5/dts[0])
# local error of step doubling is O(dt^2)
def le(h):
    u0=np.sin(7*np.pi*xg);e=np.exp(h*0+0);ue=np.linalg.solve(np.eye(N-1),0*u0)
    from scipy.linalg import expm
    ex=expm(h*Lh)@u0;return np.abs(step(u0,h)-ex).max()
print('local err ratio h->h/2',le(1e-3)/le(5e-4))
# Q382 stiffness
print('lam max',np.linalg.eigvalsh(Lh).min(),-4/dx**2)
