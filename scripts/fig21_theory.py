"""Bounds, polarization, density evolution, error exponents, dispersion for ch21."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import norm
h2=lambda x: np.where((x>0)&(x<1),-x*np.log2(np.clip(x,1e-300,1))-(1-x)*np.log2(np.clip(1-x,1e-300,1)),0.)
# 1 bounds
d=np.linspace(0.001,0.999,500); fig,ax=plt.subplots(figsize=(5.2,4.2))
x=np.linspace(0,0.5,400); ax.plot(d,1-d,'k-',label='Singleton $R\\leq 1-\\delta$')
ax.plot(x,1-h2(x/2),'r--',label='Hamming (sphere-packing) $R\\leq 1-h(\\delta/2)$')
ax.plot(d[d<=0.5],np.maximum(0,1-2*d[d<=0.5]),'b-.',label='Plotkin $R\\leq 1-2\\delta$')
ax.plot(x,1-h2(x),'c:',lw=2,label='Gilbert--Varshamov $R\\geq 1-h(\\delta)$ (achievable)')
ax.set_xlim(0,1); ax.set_ylim(0,1.02)
# (7,4) Hamming, (23,12) Golay, repetition/ RM points
for (n,k,dd,nm) in [(7,4,3,'Hamming (7,4)'),(23,12,7,'Golay (23,12)')]:
    ax.plot(dd/n,k/n,'m*' if 'Hamming' in nm else 'g^',ms=6); ax.annotate(nm,(dd/n,k/n),textcoords='offset points',xytext=(6,8),fontsize=8)
ax.set_xlabel('relative distance $\\delta=d/n$'); ax.set_ylabel('rate $R=k/n$'); ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.18),fontsize=8)
fs.save(fig,'ch21_bounds',params={}); 
print('GV rate d/n=0.11',1-h2(0.11), 'Hamming bound (7,4)',2**7/(1+7))
# 2 polarization on BEC
def pol(e,m):
    z=np.array([e])
    for _ in range(m): z=np.stack([2*z-z*z,z*z],1).reshape(-1)
    return z
fig,axs=plt.subplots(1,3,figsize=(7.2,2.6),sharey=True)
for ax,m in zip(axs,[3,6,10]):
    I=np.sort(1-pol(0.5,m)); ax.plot(np.arange(len(I))/len(I),I,'k-'); ax.set_xlabel('sorted channel index / $N$'); ax.text(0.05,0.1,f'$N=2^{{{m}}}$',fontsize=9)
axs[0].set_ylabel('capacity $I(W_N^{(i)})$ of synthetic channel')
fs.save(fig,'ch21_polar',params=dict(eps=0.5))
z=pol(0.5,10); I=1-z; print('frac >0.99',np.mean(I>0.99),'<0.01',np.mean(I<0.01),'middle',np.mean((I>0.01)&(I<0.99)))
for m in [6,10,14]: I=1-pol(0.5,m); print(m,np.mean((I>0.01)&(I<0.99)))
# 3 density evolution
def de(e,dv,dc,it=3000):
    x=e
    for _ in range(it): x=e*(1-(1-x)**(dc-1))**(dv-1)
    return x
fig,ax=plt.subplots(); xs=np.linspace(0,1,400)
for e,c,ls in [(0.38,'b','-'),(0.4294,'r','--'),(0.46,'k','-.')]:
    ax.plot(xs,e*(1-(1-xs)**5)**2,c,ls=ls,label=f'$\\epsilon={e}$')
ax.plot(xs,xs,'g:',label='$y=x$'); ax.set_xlabel('erasure probability $x_\\ell$ of variable-to-check messages'); ax.set_ylabel('next iterate $x_{\\ell+1}=\\epsilon(1-(1-x_\\ell)^5)^2$'); ax.legend()
fs.save(fig,'ch21_de',params=dict(dv=3,dc=6))
thr=brentq(lambda e:de(e,3,6)-1e-6,0.3,0.5); print('thr',thr)
for dv,dc in [(3,6),(4,8),(3,9),(5,10)]:
    t=brentq(lambda e:de(e,dv,dc)-1e-6,0.05,0.7); print(dv,dc,'rate',1-dv/dc,'thr',round(t,4),'cap',round(dv/dc,4))
# 4 exponents BSC
dl=0.05; zb=2*np.sqrt(dl*(1-dl)); 
def E0(r): return r-(1+r)*np.log2(dl**(1/(1+r))+(1-dl)**(1/(1+r)))
Er=lambda R: max(E0(r)-r*R for r in np.linspace(0,1,2001))
Ex=lambda R: max(-r*np.log2(0.5+0.5*zb**(1/r))-r*R for r in np.linspace(1,60,3000))
C=1-h2(dl); Rcr=(lambda r: (E0(r+1e-6)-E0(r-1e-6))/2e-6)(1.0)
def Esp(R):
    g=brentq(lambda g:h2(g)-(1-R),dl,0.5-1e-12); return g*np.log2(g/dl)+(1-g)*np.log2((1-g)/(1-dl))
print('C',C,'Rcr',Rcr,'Ex(0)',-0.25*np.log2(4*dl*(1-dl)))
R=np.linspace(0.005,C-0.003,300); fig,ax=plt.subplots()
ax.plot(R,[Esp(r) for r in R],'k--',label='sphere packing (upper bound)')
ax.plot(R,[Er(r) for r in R],'r-',label='random coding $E_r(R)$')
ax.plot(R[R<Rcr+0.1],[max(Ex(r),Er(r)) for r in R[R<Rcr+0.1]],'b-.',label='expurgated (with $E_r$)')
ax.axvline(Rcr,color='g',ls=':'); ax.text(Rcr+0.005,0.6,'$R_{\\rm cr}$',color='g'); ax.axvline(C,color='c',ls=':'); ax.text(C-0.1,0.6,'$C$',color='c')
ax.set_xlabel('rate $R$ (bit per channel use)'); ax.set_ylabel('error exponent $E(R)$ (bit)'); ax.set_ylim(0,1.1*Esp(0.005)); ax.legend()
fs.save(fig,'ch21_expo',params=dict(delta=dl))
n=100; print('E at R=0.5:',Er(0.5),Esp(0.5)); 
# 5 dispersion
d1=0.11; C1=1-h2(d1); V=d1*(1-d1)*np.log2((1-d1)/d1)**2; print('C',C1,'V',V)
n=np.arange(50,4001); fig,ax=plt.subplots()
for eps,c,ls in [(1e-3,'r','-'),(1e-6,'b','--')]:
    ax.plot(n,C1-np.sqrt(V/n)*norm.isf(eps)+np.log2(n)/(2*n),c,ls=ls,label=f'normal approx., $\\epsilon={eps:g}$')
ax.axhline(C1,color='k',label='capacity'); ax.set_xlabel('blocklength $n$'); ax.set_ylabel('max. rate $R$ (bit/use)'); ax.legend(loc='lower right'); ax.set_ylim(0,0.55)
fs.save(fig,'ch21_dispersion',params=dict(delta=d1))
for nn in [100,500,1000,5000]: print(nn,C1-np.sqrt(V/nn)*norm.isf(1e-3)+np.log2(nn)/(2*nn), 'eps1e-6',C1-np.sqrt(V/nn)*norm.isf(1e-6)+np.log2(nn)/(2*nn))
# blocklength to get 90% of C at eps=1e-3
nn=brentq(lambda n: C1-np.sqrt(V/n)*norm.isf(1e-3)+np.log2(n)/(2*n)-0.9*C1,50,1e6); print('n90',nn)
print('Qinv',norm.isf(1e-3),norm.isf(1e-6))
