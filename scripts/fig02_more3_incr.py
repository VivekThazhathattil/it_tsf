import numpy as np
from numpy.polynomial.hermite_e import hermegauss
from scipy.stats import norm
import figstyle as fs, matplotlib.pyplot as plt
kap=0.2;z,w=hermegauss(120);w=w/w.sum();x=np.linspace(-16,16,64001);dx=x[1]-x[0]
lam2=lambda r:kap/4*np.log(1/r)
def pdf(r):
    l=np.sqrt(lam2(r));s=np.exp(l*z-l**2)
    return sum(wi*norm.pdf(x,0,si) for wi,si in zip(w,s))
def D(p,q):
    m=p>1e-300;return (p[m]*np.log2(p[m]/q[m])).sum()*dx
G=norm.pdf(x);rs=[1,0.3,0.1,0.03,0.01];P={r:pdf(r) for r in rs}
for r in rs:
    p=P[r];print(r,'var',(p*x**2).sum()*dx,'flat',(p*x**4).sum()*dx,'F formula',3*np.exp(4*lam2(r)),'D(P||G)',D(p,G),'D(G||P)',D(G,p))
print('D(P.01||P.1)',D(P[.01],P[.1]),'D(P.1||P.01)',D(P[.1],P[.01]),'D(P.1||P.3)',D(P[.1],P[.3]),'D(P.03||P.1)',D(P[.03],P[.1]))
rr=np.logspace(-2,np.log10(0.7),25);d1=[];d2=[]
for r in rr:
    p=pdf(r);d1.append(D(p,G));d2.append(D(G,p))
d1=np.array(d1);d2=np.array(d2)
for r in (0.01,):print('N for beta=1e-3 using D(P||G)',np.log2(1e3)/D(P[r],G))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
for r,c,ls in zip((1,0.1,0.01),'kbr',['-','-.','--']):ax[0].semilogy(x,P[r],color=c,ls=ls,label='$r/L=%g$'%r)
ax[0].set_xlim(-12,12);ax[0].set_ylim(1e-12,1);ax[0].set_xlabel(r'$\delta u_r/\sigma_r$');ax[0].set_ylabel('PDF');ax[0].legend()
ax[1].loglog(rr,d1,'k-',label=r'$D(P_r\|\mathcal{N})$');ax[1].loglog(rr,d2,'r--',label=r'$D(\mathcal{N}\|P_r)$');ax[1].set_xlabel('$r/L$');ax[1].set_ylabel('relative entropy (bits)');ax[1].legend()
fig.tight_layout();fs.save(fig,'ch02_more3_incr',params=dict(kappa=kap))
