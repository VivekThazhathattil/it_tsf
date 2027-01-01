"""OGY control and master-equation checks for notes/onenote/r2e.tex, chapter 23."""
import numpy as np, math
from scipy import linalg, stats
rng=np.random.default_rng(231)
print('--10 OGY on logistic map')
r0=3.8; xs=1-1/r0; fp=2-r0; g=xs*(1-xs); print('x*',xs,'f\'',fp,'df/dr',g,'gain',-fp/g)
dmax=0.1; win=dmax*g/abs(fp); print('window half-width',win)
def run(noise,N=20000,seed=0):
    r_=np.random.default_rng(seed); x=r_.random(); t_cap=None; ctrl_on=0; unctrl_after=0; bursts=0
    inctrl=False
    for n in range(N):
        dr=0.0
        if abs(x-xs)<win:
            dr=-fp/g*(x-xs); 
            if t_cap is None: t_cap=n
        x=(r0+dr)*x*(1-x)+noise*r_.normal(); x=min(max(x,1e-6),1-1e-6)
        if t_cap is not None and abs(x-xs)>win: unctrl_after+=1
    return t_cap,unctrl_after
caps=[run(0.0,N=5000,seed=s)[0] for s in range(200)]; print('capture time noise 0: mean',np.mean(caps),'median',np.median(caps),'max',max(caps))
# fraction of time outside window after capture, with noise
for nz in (0.0,1e-4,1e-3,1e-2):
    res=[run(nz,N=20000,seed=s) for s in range(20)]
    print('noise',nz,'mean capture',np.mean([r[0] for r in res]),'fraction of post-capture steps outside window',np.mean([r[1]/(20000-r[0]) for r in res]))
# invariant density at x*: estimate P(|x-x*|<win)
x=0.3;c=0;M=2*10**6
for i in range(1000): x=r0*x*(1-x)
for i in range(M):
    x=r0*x*(1-x); c+=abs(x-xs)<win
print('P(in window) uncontrolled',c/M,'-> mean wait',M/c)
print('--11 master equation')
nmax=60; lam,mu=4.0,1.0
Q=np.zeros((nmax+1,nmax+1))
for n in range(nmax+1):
    if n<nmax: Q[n+1,n]+=lam; Q[n,n]-=lam
    if n>0: Q[n-1,n]+=mu*n; Q[n,n]-=mu*n
w,v=linalg.eig(Q); p=np.real(v[:,np.argmin(abs(w))]); p/=p.sum(); n_=np.arange(nmax+1)
print('mean',p@n_,'var',p@n_**2-(p@n_)**2,'max abs diff from Poisson',np.max(abs(p-stats.poisson.pmf(n_,lam/mu))))
print('slowest nonzero eigenvalue',sorted(np.real(w))[-2],'expect -mu',-mu)
# detailed balance
print('detailed balance max violation',max(abs(lam*p[n]-mu*(n+1)*p[n+1]) for n in range(nmax)))
# batch immigration geometric batch
lamb=2.0; pg=0.5; kmax=60; Qb=np.zeros((nmax+1,nmax+1))
bs=np.arange(1,kmax+1); pb=pg*(1-pg)**(bs-1); pb/=pb.sum(); m1=pb@bs; m2=pb@bs**2
for n in range(nmax+1):
    for b,pbk in zip(bs,pb):
        if n+b<=nmax: Qb[n+b,n]+=lamb*pbk; Qb[n,n]-=lamb*pbk
        else: pass
    if n>0: Qb[n-1,n]+=mu*n; Qb[n,n]-=mu*n
w,v=linalg.eig(Qb); pq=np.real(v[:,np.argmin(abs(w))]); pq/=pq.sum()
mean=pq@n_; var=pq@n_**2-mean**2; print('batch: m1,m2',m1,m2,'mean',mean,'theory',lamb*m1/mu,'var',var,'theory',lamb*m2/(2*mu),'Fano',var/mean,'theory',m2/(2*m1))
# Gillespie for pure immigration-death autocorrelation
def gil(T=200000.):
    n=4;t=0;ts=[];ns=[]
    while t<T:
        rt=lam+mu*n; t+=rng.exponential(1/rt); n+= 1 if rng.random()<lam/rt else -1; ts.append(t); ns.append(n)
    return np.array(ts),np.array(ns)
ts,ns=gil(20000.); grid=np.arange(100,ts[-1],0.5); idx=np.searchsorted(ts,grid)-0; xg=ns[np.clip(idx,0,len(ns)-1)].astype(float)
xg-=xg.mean(); ac=[np.mean(xg[:len(xg)-k]*xg[k:])/np.var(xg) for k in (0,2,4,6)]  # lag k*0.5
print('autocorr at lags 0,1,2,3',ac,'theory',[math.exp(-mu*0.5*k) for k in (0,2,4,6)],'sim mean/var',xg.mean()+0,np.var(xg))
