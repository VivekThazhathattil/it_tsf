import numpy as np
from scipy.integrate import solve_ivp
rng=np.random.default_rng(0)
f=lambda x,v: -x-0.8*x**3-0.1*v          # truth (damped Duffing)
def sample(n,r0,r1):
    r=np.sqrt(rng.uniform(r0**2,r1**2,n)); t=rng.uniform(0,2*np.pi,n); return r*np.cos(t),r*np.sin(t)
x,v=sample(40,0,1.0); a=f(x,v)+0.02*rng.normal(size=40)
def rbf(A,B,l): d=((A[:,None,:]-B[None,:,:])**2).sum(-1); return np.exp(-d/(2*l*l))
X=np.c_[x,v]
Phi=np.c_[-x,-v]; cl=np.linalg.lstsq(Phi,a,rcond=None)[0]
phys=lambda X: -cl[0]*X[:,0]-cl[1]*X[:,1]
def krr(Xtr,ytr,l=0.6,lam=1e-3):
    al=np.linalg.solve(rbf(Xtr,Xtr,l)+lam*np.eye(len(Xtr)),ytr); return lambda Xt: rbf(Xt,Xtr,l)@al
dd=krr(X,a)
res=a-phys(X); rr=krr(X,res); hyb=lambda Xt: phys(Xt)+rr(Xt)
print('linear coeffs',cl)
for name,(r0,r1) in {'train range r<=1':(0,1),'extrap 1.5<r<2':(1.5,2.0)}.items():
    xs,vs=sample(2000,r0,r1); Xt=np.c_[xs,vs]; yt=f(xs,vs)
    print(name,{k:float(np.sqrt(np.mean((g(Xt)-yt)**2))) for k,g in [('phys',phys),('data',dd),('hybrid',hyb)]})
# rollout error from x0=1.8
def roll(g,x0,v0,T=10):
    s=solve_ivp(lambda t,y:[y[1],g(np.array([y]))[0]],[0,T],[x0,v0],t_eval=np.linspace(0,T,201),rtol=1e-8,atol=1e-10); return s.y[0]
tr=roll(lambda X: f(X[:,0],X[:,1]),0.5,0,10); 
for x0 in (0.5,1.8):
    tr=roll(lambda X: f(X[:,0],X[:,1]),x0,0); print('rollout x0',x0,{k:float(np.sqrt(np.mean((roll(g,x0,0)-tr)**2))) for k,g in [('phys',phys),('data',dd),('hybrid',hyb)]})
P3=np.c_[-x,-x**3,-v]; c3=np.linalg.lstsq(P3,a,rcond=None)[0]; print('cubic-form coeffs',c3)
xs,vs=sample(2000,1.5,2.0); print('cubic-form extrap rmse',np.sqrt(np.mean((np.c_[-xs,-xs**3,-vs]@c3-f(xs,vs))**2)))
