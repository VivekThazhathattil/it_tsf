import numpy as np
from scipy.special import ellipj, ellipk
from scipy.integrate import solve_ivp
rng=np.random.default_rng(1)
# Q1 friendship paradox
n=9; print('star k=9: mean deg',2*n/(n+1),'friend mean',(n+1)/2)
N=20000;m=3;deg=np.zeros(N,int);edges=[];targets=list(range(m))
rep=[]
for v in range(m,N):
    ch=set()
    while len(ch)<m: ch.add(rep[rng.integers(len(rep))] if rep else targets[rng.integers(m)]) if rep else ch.add(targets[len(ch)])
    for u in ch: edges.append((v,u)); rep+= [v,u]
E=np.array(edges);d=np.bincount(E.ravel(),minlength=N)
print('BA N',N,'<k>',d.mean(),'<k2>/<k>',(d**2).mean()/d.mean(),'kmax',d.max())
# fraction of nodes with fewer friends than avg friend
nb=np.bincount(E[:,0],weights=d[E[:,1]],minlength=N)+np.bincount(E[:,1],weights=d[E[:,0]],minlength=N)
mf=nb/d; print('frac nodes whose friends have more friends on average',(mf>d).mean())
# Q2
for a in [0,1,3]:
    v=1+a*a;m4=a**4+6*a*a+3;print('sym a',a,'var',v,'beta2',m4/v**2,'excess',m4/v**2-3)
x=np.concatenate([rng.normal(-3,1,75000),rng.normal(3,1,25000)])
from scipy.stats import skew,kurtosis
s=skew(x);k=kurtosis(x);print('asym 0.75/0.25 a=3: skew',s,'exc kurt',k,'BC',(s*s+1)/(k+3))
# exact
w=.75;mu=3*(1-2*w)*-1  # mean = w*(-3)+(1-w)*3
mu=-3*w+3*(1-w);print('mean',mu)
# Q3 Lorenz tangent perturbation
def lor(t,s,sg=10,r=28,b=8/3): return [sg*(s[1]-s[0]),s[0]*(r-s[2])-s[1],s[0]*s[1]-b*s[2]]
s0=solve_ivp(lor,[0,30],[1,1,1],rtol=1e-11,atol=1e-12).y[:,-1]
f0=np.array(lor(0,s0));eps=1e-7
def run(s,T):return solve_ivp(lor,[0,T],s,rtol=1e-12,atol=1e-13).y[:,-1]
for T in [1,2,5]:
    a=run(s0,T);b=run(s0+eps*f0/np.linalg.norm(f0),T);c=run(s0+eps*np.array([1,0,0])*0+eps*np.array([0,0,1]),T)
    print('Lorenz T',T,'tangent pert growth',np.linalg.norm(b-a)/eps,' |f(T)|/|f(0)|',np.linalg.norm(lor(0,a))/np.linalg.norm(f0),' transverse growth',np.linalg.norm(c-a)/eps)
# logistic r=4
f=lambda x:4*x*(1-x)
x=0.3;o=[x]
for i in range(20):x=f(x);o.append(x)
print('r=4 x0=.3 x1',o[1],'|x_{n+1}-x_n| n=0..9',np.round(np.abs(np.diff(o))[:10],3))
x=0.3;y=0.3+1e-10;sep=[]
for i in range(40):
    x=f(x);y=f(y);sep.append(abs(x-y))
print('tiny delta sep n=10,20,30',sep[9],sep[19],sep[29])
# Q4
r=3.2;x=0.5
for i in range(1000):x=r*x*(1-x)
p1=x;p2=r*p1*(1-p1);lam=0.5*np.log(abs(r*(1-2*p1)*r*(1-2*p2)));print('r=3.2 cycle',p1,p2,'diff',abs(p1-p2),'lambda',lam)
print('unstable slow: ln1.01',np.log(1.01))
# Q6
r=3.9;x=0.3;L=[];lam=0
N=200000;xs=np.empty(N)
for i in range(N):xs[i]=x;x=r*x*(1-x)
ln=np.log(np.abs(r*(1-2*xs)));print('r=3.9 lambda',ln.mean())
w=10;loc=np.convolve(ln,np.ones(w)/w,'valid');print('10-step local exponent: frac negative',(loc<0).mean(),'min',loc.min(),'max',loc.max())
x=0.3;y=0.3+1e-12;mind=[];sat=[]
for i in range(200000):
    x=f(x);y=f(y);
    if i>100:mind.append(abs(x-y))
mind=np.array(mind);print('r=4 two copies after saturation: median sep',np.median(mind),'frac of steps with sep<1e-2',(mind<1e-2).mean(),'<1e-3',(mind<1e-3).mean(), 'max',mind.max())
# Q7
A=rng.normal(size=(6,6));ev=np.linalg.eigvals(A);print('eig',np.sort(np.abs(ev))[::-1])
v=rng.normal(size=6);l=np.sort(np.abs(ev))[::-1]
for k in range(60):
    v=A@v;v/=np.linalg.norm(v)
w_,V=np.linalg.eig(A);i=np.argmax(abs(w_));print('rate',l[1]/l[0])
R=np.array([[0,-1],[1,0]]);print('rotation eig',np.linalg.eigvals(R))
# Q8
for m in [0,0.5,0.99]:
    K=ellipk(m);print('m',m,'K',K,'T/T0',2*K/np.pi)
m=np.sin(np.pi/4)**2;K=ellipk(m)
sol=solve_ivp(lambda t,y:[y[1],-np.sin(y[0])],[0,12],[np.pi/2,0],rtol=1e-11,atol=1e-12,dense_output=True)
t=np.linspace(0,12,5);sn,cn,dn,ph=ellipj(K-t,m) if False else ellipj(t+K,m)
# pendulum from rest at theta0: sin(th/2)=k sn(K - t? ) use cn: sin(th/2)=k*cd? use th=2asin(k*sn(K+t))
th=2*np.arcsin(np.sqrt(m)*ellipj(t+K,m)[0]);print('pendulum max err',np.max(np.abs(th-sol.sol(t)[0])))
print('T/T0 numerics: first return to 0 velocity half', 'K ratio',2*K/np.pi)
