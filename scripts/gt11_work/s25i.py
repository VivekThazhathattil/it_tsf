import numpy as np, json
from scipy.optimize import brentq
bD=3.0
def roots(b,bD):
    a,bb,c=bD,b-bD,1-b;disc=bb*bb-4*a*c
    if disc<0:return []
    r=[(-bb+s*np.sqrt(disc))/(2*a) for s in (-1,1)];return [x for x in r if 0<x<1]
bsn=-bD+np.sqrt(bD*bD+bD*0+ (bD**2-bD*0) -bD**2+ 0) if False else None
# solve discriminant zero for beta
f=lambda b:(b-bD)**2-4*bD*(1-b);bsn=brentq(f,0.01,0.99);print('saddle-node beta',bsn,'(closed form',-bD+np.sqrt(bD*bD+bD*0+3*0) if False else '',') = sqrt(4*bD)-... check',-3+np.sqrt(12))
for b in (0.3,0.4,0.46,0.5,0.7,0.9,1.0,1.1,1.5):print(b,[round(x,4) for x in roots(b,bD)])
# stochastic simulation on random complex
rg=np.random.default_rng(1);N=3000;kmean=20;kd=6;mu=0.05
E=rg.integers(0,N,(N*kmean//2,2));E=E[E[:,0]!=E[:,1]]
T=rg.integers(0,N,(N*kd//3,3));T=T[(T[:,0]!=T[:,1])&(T[:,1]!=T[:,2])&(T[:,0]!=T[:,2])]
def sim(beta,rho0,steps=4000,seed=0):
    r=np.random.default_rng(seed);lam=beta*mu/kmean;lamD=bD*mu/kd
    x=(r.random(N)<rho0);hist=[]
    for t in range(steps):
        inf=np.zeros(N)  # number of infected neighbours via edges
        i0=x[E[:,0]];i1=x[E[:,1]]
        n_edge=np.bincount(E[:,0],weights=i1,minlength=N)+np.bincount(E[:,1],weights=i0,minlength=N)
        s=x[T].sum(1);
        n_tri=np.zeros(N)
        for c in range(3):
            m=(s-x[T[:,c]]==2)  # other two infected
            n_tri+=np.bincount(T[:,c],weights=m,minlength=N)
        pinf=1-np.exp(-(lam*n_edge+lamD*n_tri))
        new=np.where(x,r.random(N)>mu,r.random(N)<pinf)
        x=new;hist.append(x.mean())
    return np.mean(hist[-1000:])
out={}
for b in (0.4,0.6,0.8,1.0,1.2):
    out[b]=(sim(b,0.01),sim(b,0.8));print('beta',b,'from rho0=0.01:',round(out[b][0],3),'from rho0=0.8:',round(out[b][1],3),'MF roots',[round(x,3) for x in roots(b,bD)],flush=True)
json.dump({str(k):v for k,v in out.items()},open('simpsis.json','w'))
