"""Round-2 figures for chapter 17: AR(1) side information, finite-length Slepian-Wolf, uncorrelated-but-dependent, model mismatch."""
import numpy as np, figstyle as fs
from figstyle import plt
from scipy.stats import norm, binom
from scipy.special import gammaln
rng=np.random.default_rng(3)
# A: conditioning on the previous sample of a Gaussian AR(1) signal, rho=exp(-dt/T)
def Hq(P):
    P=P[P>0]; return -(P*np.log2(P)).sum()
Dl=0.25; edges=np.arange(-5,5+Dl/2,Dl); 
def joint(rho):
    c=norm.cdf(edges/1.0); n=len(edges)-1
    # P(x in bin i, y in bin j) by 2D integration on fine grid
    from scipy.stats import multivariate_normal as mvn
    cov=[[1,rho],[rho,1]]; F=np.array([[mvn.cdf([a,b],mean=[0,0],cov=cov) for b in edges] for a in edges])
    return F[1:,1:]-F[:-1,1:]-F[1:,:-1]+F[:-1,:-1]
x=np.logspace(-1.5,0.7,13); ex=[];fo=[]
for r in np.exp(-x):
    J=joint(r); J=np.clip(J,0,None); J/=J.sum(); px=J.sum(1); ex.append(Hq(px)-(Hq(J)-Hq(px))); fo.append(0.5*np.log2(1/(1-r**2)))
xf=np.logspace(-1.5,0.7,200); print('H(X) quant',Hq(np.diff(norm.cdf(edges))),'saving at dt/T=0.1',0.5*np.log2(1/(1-np.exp(-0.2))),0.5*np.log2(1/(1-np.exp(-2))),0.5*np.log2(1/(1-np.exp(-0.2))))
for xx in (0.1,1.0): print(xx,0.5*np.log2(1/(1-np.exp(-2*xx))))
fig,ax=plt.subplots(figsize=(4.8,3.4))
ax.semilogx(xf,0.5*np.log2(1/(1-np.exp(-2*xf))),'k-',label=r'$\frac{1}{2}\log_2\frac{1}{1-\rho^2}$')
ax.semilogx(x,ex,'ro',ms=4,label='exact, bins of width $0.25\\sigma$')
ax.set_xlabel(r'sampling interval over correlation time $\Delta t/T$'); ax.set_ylabel('bits saved per sample'); ax.legend()
fs.save(fig,'ch17_more2_ar1',params=dict(Delta=Dl))
print('exact',np.round(ex,3),np.round(fo,3))
# B: finite length SW, Z ~ Bern(p), p=0.1
p=0.1; Hp=-(p*np.log2(p)+(1-p)*np.log2(1-p)); V=p*(1-p)*np.log2((1-p)/p)**2; print('H',Hp,'V',V)
def exact_rate(n,eps):
    # smallest set of sequences (most likely first = increasing weight) with prob >= 1-eps
    k=np.arange(n+1); logC=gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1); pk=binom.pmf(k,n,p); cum=np.cumsum(pk)
    j=np.searchsorted(cum,1-eps); prev=cum[j-1] if j>0 else 0.
    # include partial weight class j: fraction needed
    from scipy.special import logsumexp
    ln=logsumexp(np.append(logC[:j],np.log((1-eps-prev)/pk[j])+logC[j]))
    return ln/np.log(2)/n
fig,axs=plt.subplots(1,2,figsize=(7.4,3.2))
ns=np.unique(np.logspace(1.3,3.7,30).astype(int)); eps=1e-3
axs[0].semilogx(ns,[exact_rate(n,eps) for n in ns],'k-',label='exact optimum')
axs[0].semilogx(ns,Hp+np.sqrt(V/ns)*norm.isf(eps),'r--',label=r'$H+\sqrt{V/n}\,Q^{-1}(\epsilon)$')
axs[0].axhline(Hp,color='b',ls='-.',label='$H(p)$'); axs[0].set_xlabel('block length $n$'); axs[0].set_ylabel('rate (bit per symbol)'); axs[0].legend(fontsize=7)
for n in (100,1000,10000): print(n,exact_rate(n,eps),Hp+np.sqrt(V/n)*norm.isf(eps))
# random linear binning n=20
n=20; N=1<<n; idx=np.arange(N,dtype=np.uint32); w=np.zeros(N,dtype=np.int8)
for b in range(n): w+=((idx>>b)&1).astype(np.int8)
order=np.argsort(w,kind='stable'); pw=(p**w)*((1-p)**(n-w))
ms=np.arange(6,n+1); opt=[];lin=[]
ps=np.sort(pw)[::-1]; cp=np.cumsum(ps)
for m in ms:
    opt.append(1-cp[min(2**m,N)-1])
    errs=[]
    for rep in range(4):
        cols=rng.integers(0,1<<m,size=n,dtype=np.int64); syn=np.zeros(N,dtype=np.int64)
        for b in range(n): syn^=np.where((idx>>b)&1,cols[b],0)
        so=syn[order]; _,first=np.unique(so,return_index=True); lead=order[first]; errs.append(1-pw[lead].sum())
    lin.append(np.mean(errs))
axs[1].semilogy(ms/n,opt,'k-',label='optimal (any) binning'); axs[1].semilogy(ms/n,np.maximum(lin,1e-9),'ro--',ms=3,label='random linear binning')
axs[1].axvline(Hp,color='b',ls='-.'); axs[1].set_xlabel('rate $m/n$ (bit per symbol), $n=20$'); axs[1].set_ylabel('error probability'); axs[1].legend(fontsize=7)
fig.subplots_adjust(wspace=0.38)
fs.save(fig,'ch17_more2_finite',params=dict(p=p,eps=eps,n_sim=20))
print('m',ms.tolist()); print('opt',np.round(opt,4).tolist()); print('lin',np.round(lin,4).tolist())
# C: uncorrelated but dependent
N=200000; X=rng.standard_normal(N); Y=X**2+0.1*rng.standard_normal(N); print('corr',np.corrcoef(X,Y)[0,1])
Hx,xe,ye=np.histogram2d(X,Y,bins=[60,60],range=[[-3,3],[-0.5,9]]); P=Hx/Hx.sum(); px=P.sum(1); py=P.sum(0)
mi=sum(P[i,j]*np.log2(P[i,j]/px[i]/py[j]) for i in range(60) for j in range(60) if P[i,j]>0); print('MI binned',mi)
fig,ax=plt.subplots(figsize=(4.6,3.4)); ax.plot(X[:3000],Y[:3000],'k.',ms=1.5); ax.set_xlabel('$X$'); ax.set_ylabel('$Y=X^2+0.1\\,W$'); ax.set_xlim(-3.5,3.5)
fs.save(fig,'ch17_more2_uncorr',params=dict(N=N))
# D: mismatch
n=1000; p0=0.08; k=np.arange(n+1)
ks=binom.isf(1e-3,n,p0).astype(int); m=np.log2(np.exp(gammaln(n+1)-gammaln(np.arange(ks+1)+1)-gammaln(n-np.arange(ks+1)+1)).sum()); print('ks',ks,'m',m,m/n,'H(p0)',-(p0*np.log2(p0)+(1-p0)*np.log2(1-p0)))
pt=np.linspace(0.04,0.14,100); fig,ax=plt.subplots(figsize=(4.8,3.4))
ax.semilogy(pt,binom.sf(ks,n,pt),'k-'); ax.axvline(p0,color='r',ls='--'); ax.set_xlabel('true crossover probability $p$'); ax.set_ylabel('failure probability'); ax.set_ylim(1e-6,1.5)
for pp in (0.08,0.09,0.10,0.12): print(pp,binom.sf(ks,n,pp))
fs.save(fig,'ch17_more2_mismatch',params=dict(n=n,p0=p0))
