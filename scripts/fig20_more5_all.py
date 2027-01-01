"""ch20 round-5 figures: negentropy vs skewness/flatness, entropic CLT, effective number of states."""
import numpy as np, figstyle as fs
from scipy import stats
from scipy.signal import fftconvolve
plt = fs.plt
LN2 = np.log(2)
def negent_nats(pdf, lo, hi, n=400001):
    x = np.linspace(lo, hi, n); f = pdf(x); dx = x[1]-x[0]; m = np.sum(x*f)*dx; v = np.sum((x-m)**2*f)*dx
    mask = f > 1e-300; h = -np.sum(f[mask]*np.log(f[mask]))*dx
    return 0.5*np.log(2*np.pi*np.e*v)-h
# (A) gamma family: S=2/sqrt(k), Kex=6/k ; symmetric mixture of two Gaussians: S=0, Kex from variance ratio
print('--- A gamma')
ks = np.array([1,2,4,8,16,32,64,128,256]); Jg = []; Ja = []
for k in ks:
    J = negent_nats(lambda x: stats.gamma.pdf(x, k), 1e-12, k+60*np.sqrt(k)+50); Jg.append(J)
    S = 2/np.sqrt(k); K = 6/k; Ja.append(S**2/12+K**2/48); print(k, 'S=%.3f K=%.3f exact %.5f approx %.5f'%(S,K,J,Ja[-1]))
print('--- B mixture of two zero-mean Gaussians with weights w, 1-w, std s1,s2, unit total variance')
rs = np.array([1,1.2,1.5,2,2.5,3,4,6]); Jm=[]; Jma=[]; Kx=[]
w = 0.9
for r in rs:   # s2/s1=r
    s1 = 1/np.sqrt(w+(1-w)*r**2); s2 = r*s1
    pdf = lambda x: w*stats.norm.pdf(x,0,s1)+(1-w)*stats.norm.pdf(x,0,s2)
    J = negent_nats(pdf,-40,40); K = 3*(w*s1**4+(1-w)*s2**4)-3; Jm.append(J); Kx.append(K); Jma.append(K**2/48)
    print(r,'Kex=%.3f exact %.5f approx %.5f'%(K,J,K**2/48))
# uniform and Laplace
print('uniform exact', 0.5*np.log(2*np.pi*np.e/12), 'approx', 1.2**2/48, 'Laplace exact', 0.5*np.log(2*np.pi*np.e*2)-(1+np.log(2*np.sqrt(0.5))) if False else None)
# (C) entropic CLT, exact densities: sum of n uniforms = Irwin-Hall; sum of n exponentials = gamma(n)
from scipy.stats import irwinhall
nmax=16; ns=np.arange(1,nmax+1)
Du=[negent_nats(lambda x,n=n: irwinhall.pdf(x,n),0,n,n=800001) for n in ns]
De=[negent_nats(lambda x,n=n: stats.gamma.pdf(x,n),1e-12,n+60*np.sqrt(n)+50) for n in ns]
print('--- C entropic CLT: n, D (nats)')
for n,du,de in zip(ns,Du,De): print(n,'unif %.6f (pred (K/n)^2/48=%.6f) | exp %.5f (pred %.5f)'%(du,(1.2/n)**2/48,de,4/n/12+(6/n)**2/48))
ru=[(n,d,0) for n,d in zip(ns,Du)]; re_=[(n,d,0) for n,d in zip(ns,De)]
# (D) effective number of states
N=64; k = np.arange(1,N+1)
spec = {'POD-like $k^{-5/3}$':k**(-5/3.), 'geometric $0.8^k$':0.8**k, 'flat on 16 modes':np.r_[np.ones(16),np.zeros(48)]}
alphas = np.array([0.0,0.25,0.5,0.75,0.9999,1.5,2,3,5,10]); alphas = np.sort(np.unique(np.r_[np.linspace(0.05,6,120)]))
def Dalpha(p,a):
    p = p[p>0]
    return np.exp(-np.sum(p*np.log(p))) if abs(a-1)<1e-9 else np.sum(p**a)**(1/(1-a))
print('--- D')
tab={}
for nm,s in spec.items():
    p = s/s.sum(); H = -np.sum(p[p>0]*np.log2(p[p>0])); cs=np.cumsum(p)
    print(nm,'H=%.3f bits 2^H=%.2f 1/sum p^2=%.2f 1/pmax=%.2f modes for 90%%: %d'%(H,2**H,1/np.sum(p**2),1/p.max(),np.searchsorted(cs,0.9)+1))
    tab[nm]=p
# figures
fig,ax = plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].loglog(ks, 1.0*np.array(Jg)/LN2, 'ko-', label='exact, gamma')
ax[0].loglog(ks, np.array(Ja)/LN2, 'r--s', label=r'$S^2/12+K^2/48$')
ax[0].set_xlabel('gamma shape $k$ (skewness $S=2/\\sqrt{k}$)'); ax[0].set_ylabel('negentropy $J$ (bit)'); ax[0].legend()
ax[1].loglog(Kx[1:], np.array(Jm[1:])/LN2,'ko-',label='exact, mixture')
ax[1].loglog(Kx[1:], np.array(Jma[1:])/LN2,'r--s',label=r'$K^2/48$')
ax[1].set_xlabel('excess kurtosis $K$ (flatness $-3$)'); ax[1].set_ylabel('negentropy $J$ (bit)'); ax[1].legend()
fig.tight_layout(); fs.save(fig,'ch20_more5_negent',params=dict(note='exact numerical quadrature'))
fig,ax = plt.subplots(figsize=(5.2,3.3))
ax.loglog(ns,[d/LN2 for _,d,_ in ru],'ko-',label='uniform, relative entropy to Gaussian')
ax.loglog(ns,[d/LN2 for _,d,_ in re_],'rs--',label='exponential, relative entropy to Gaussian')
ax.loglog(ns,[(1.2/n)**2/48/LN2 for n in ns],'b-.',label='$(K/n)^2/48$, uniform')
ax.loglog(ns,[(1/(3*n)+(6/n)**2/48)/LN2 for n in ns],'c:',label='$S^2/12+K^2/48$, exponential')
ax.set_xlabel('number of summed variables $n$'); ax.set_ylabel('divergence from Gaussian (bit)'); ax.set_ylim(3e-5,3); ax.legend(fontsize=8,loc='lower left')
fig.tight_layout(); fs.save(fig,'ch20_more5_entclt',params=dict(nmax=nmax))
fig,ax = plt.subplots(figsize=(5.2,3.3))
for (nm,p),c,ls in zip(tab.items(),'krb',fs.LS):
    ax.plot(alphas,[Dalpha(p,a) for a in alphas],color=c,ls=ls,label=nm)
ax.set_xlabel(r'order $\alpha$ of the Rényi entropy'); ax.set_ylabel(r'effective number of modes $e^{H_\alpha}$'); ax.set_yscale('log'); ax.legend(fontsize=8)
fig.tight_layout(); fs.save(fig,'ch20_more5_effnum',params=dict(N=N))
# dice exam
import itertools
from collections import Counter
def H(c): 
    p=np.array(list(c.values()),float); p/=p.sum(); return -np.sum(p*np.log2(p))
pairs=list(itertools.product(range(1,7),range(1,7)))
HS=H(Counter(a+b for a,b in pairs)); HM=H(Counter(max(a,b) for a,b in pairs)); HSM=H(Counter((a+b,max(a,b)) for a,b in pairs)); HX=np.log2(36)
HSD1=H(Counter((a+b,a) for a,b in pairs))
print('--- dice: H(S)=%.4f H(M)=%.4f H(S,M)=%.4f I(S;M)=%.4f H(X|S)=%.4f H(S|D1)=%.4f I(S;D1)=%.4f H(D1|S)=%.4f'%(HS,HM,HSM,HS+HM-HSM,HX-HS,HSD1-np.log2(6),HS-(HSD1-np.log2(6)),HSD1-HS))
HSgivenM = HSM-HM; print('H(S|M)=%.4f H(M|S)=%.4f H(D1,D2|S,M)=%.4f'%(HSgivenM,HSM-HS,HX-HSM))
