import numpy as np
from scipy.optimize import brentq, minimize
from scipy.integrate import quad
def wf(nu,P):
    nu=np.asarray(nu,float); mu=brentq(lambda m:np.maximum(m-nu,0).sum()-P,nu.min(),nu.max()+P); return mu,np.maximum(mu-nu,0)
C=lambda p,nu:0.5*np.log2(1+p/nu)
# Q1251
h2=np.array([2,1,.5,1,.1]);N=np.array([1,.5,1,3,1.]);nu=N/h2;P=6
mu,p=wf(nu,P);print('nu',nu,'mu',mu,'P*',p,'sum',p.sum(),'C',C(p,nu).sum(),'equal',C(P/5*np.ones(5),nu).sum(),'best only',C(np.array([P,0,0,0,0]),nu).sum())
# BPSK mutual information (bits per real use) at snr s
def Ibpsk(s):
    if s<1e-12:return 0.
    f=lambda z:np.exp(-z*z/2)/np.sqrt(2*np.pi)*np.log2(1+np.exp(-2*s+2*np.sqrt(s)*z))
    return 1-quad(f,-12,12,limit=200)[0]
nu=np.array([0.25,1,4,16.]);P=12
mu,p=wf(nu,P);print('Gauss WF',mu,p,'Gaussian C',C(p,nu).sum(),'BPSK rate with WF alloc',sum(Ibpsk(pi/n) for pi,n in zip(p,nu)),'Gauss caps per ch',C(p,nu))
for name,q in [('equal',np.full(4,P/4))]:print(name,sum(Ibpsk(a/n) for a,n in zip(q,nu)),C(q,nu).sum())
obj=lambda x:-sum(Ibpsk(max(a,0)/n) for a,n in zip(x*P/np.sum(x),nu))
best=None
for x0 in [p/P+.01,np.ones(4)/4,[.1,.3,.3,.3]]:
    r=minimize(obj,np.maximum(x0,1e-3),method='Nelder-Mead',options=dict(xatol=1e-6,fatol=1e-10,maxiter=4000))
    if best is None or r.fun<best.fun:best=r
q=best.x*P/best.x.sum();print('mercury opt',q,-best.fun, 'per-ch',[Ibpsk(a/n) for a,n in zip(q,nu)])
# CSI error: lognormal error on nu
rng=np.random.default_rng(1);nu=np.array([0.5,1,2,4.]);P=6;mu,pt=wf(nu,P);Ct=C(pt,nu).sum();print('true WF',pt,Ct)
for sig in [.2,.5,1.]:
    L=[]
    for _ in range(4000):
        ne=nu*np.exp(sig*rng.standard_normal(4));_,pe=wf(ne,P);L.append(Ct-C(pe,nu).sum())
    print(sig,np.mean(L),np.mean(L)/Ct)
# inverse WF
lam=np.array([4,2,1,.25]);th=brentq(lambda t:(0.5*np.log2(lam/np.minimum(lam,t))).sum()-3,.01,4);print('theta',th,np.minimum(lam,th),(0.5*np.log2(lam/np.minimum(lam,th))).sum())
D=1.5;th=brentq(lambda t:np.minimum(lam,t).sum()-D,.001,4);print('theta D=1.5',th,np.minimum(lam,th),(0.5*np.log2(lam/np.minimum(lam,th))).sum())
