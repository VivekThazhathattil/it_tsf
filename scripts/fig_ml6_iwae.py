import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy.special import logsumexp
rng=np.random.default_rng(4);x=1.5;lp=-0.5*np.log(4*np.pi)-x**2/4
def bound(K,a,s,N=20000):
    z=a+s*rng.normal(size=(N,K));lw=-z**2/2-(x-z)**2/2-np.log(2*np.pi)+0.5*np.log(2*np.pi*s**2)+(z-a)**2/(2*s**2)-0.5*np.log(2*np.pi)*0
    lw=-0.5*np.log(2*np.pi)-z**2/2-0.5*np.log(2*np.pi)-(x-z)**2/2+0.5*np.log(2*np.pi*s**2)+(z-a)**2/(2*s**2)
    return np.mean(logsumexp(lw,axis=1)-np.log(K))
Ks=np.array([1,2,5,10,25,50,125,300]);fig,ax=plt.subplots()
for i,(a,s,lab) in enumerate([(x/2,np.sqrt(.5),'exact posterior'),(x/2+.5,np.sqrt(.5),'mean shifted by 0.5'),(x/2,.3,'too narrow, $s=0.3$')]):
    ax.plot(Ks,[bound(K,a,s) for K in Ks],color='krb'[i],ls=fs.LS[i],marker='o',ms=3,label=lab)
ax.axhline(lp,color='g',ls=':',label=r'$\log p(x)$');ax.set_xscale('log');ax.set_xlabel('number of samples $K$');ax.set_ylabel('bound on $\\log p(x)$');ax.legend()
fs.save(fig,'ch34_ml_iwae',params=dict(x=x,N=20000))
