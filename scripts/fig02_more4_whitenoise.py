import numpy as np, itertools
import figstyle as fs, matplotlib.pyplot as plt
# period-3 process: bits b1,b2 fair, b3=b1 XOR b2, random phase (stationary)
def seqs(n):
    d={}
    for ph in range(3):
        nb=(n+ph+2)//3
        for free in itertools.product((0,1),repeat=2*nb):
            bits=[]
            for k in range(nb):bits+=[free[2*k],free[2*k+1],free[2*k]^free[2*k+1]]
            s=tuple(bits[ph:ph+n]);d[s]=d.get(s,0)+1/(3*4**nb)
    return d
def H(d):p=np.array(list(d.values()));return -(p*np.log2(p)).sum()
ns=np.arange(1,14);Hn=np.array([H(seqs(n)) for n in ns]);print('H_n',np.round(Hn,3));print('H_n/n',np.round(Hn/ns,3));print('increments',np.round(np.diff(Hn),3))
# check pairwise independence and zero correlation, n=9
d=seqs(9);ok=True;corr=[]
for i,j in itertools.combinations(range(9),2):
    J=np.zeros((2,2))
    for s,p in d.items():J[s[i],s[j]]+=p
    ok&=np.allclose(J,.25)
print('all pairs uniform/independent',ok)
tri=np.zeros((2,2,2))
for s,p in seqs(3).items():tri[s]+=p
print('3-block distribution',tri.ravel(),'P(b1^b2^b3=0)=',sum(p for s,p in seqs(3).items() if (s[0]^s[1]^s[2])==0))
# simulated autocorrelation
rng=np.random.default_rng(1);N=300000;b=rng.integers(0,2,(N//3,2));x=np.column_stack([b,b[:,0]^b[:,1]]).ravel()[int(rng.integers(3)):]
z=2.*x-1;z-=z.mean();ac=[(z[:-k]*z[k:]).mean()/z.var() if k else 1 for k in range(0,13)];print('acf',np.round(ac,4))
# Gaussian AR(1): entropy rate deficit
rho=np.linspace(0,.99,100);dfc=-.5*np.log2(1-rho**2)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
ax[0].plot(ns,Hn/ns,'k-o',ms=3,label='$H(X^n)/n$');ax[0].plot(ns[1:],np.diff(Hn),'r--s',ms=3,label='$H(X_n|X^{n-1})$');ax[0].axhline(2/3,color='b',ls='-.',lw=1,label='$2/3$ bit');ax[0].axhline(1,color='k',ls=':',lw=1)
ax[0].plot(np.arange(0,13),ac[:13],'g^',mfc='none',ms=4,label='autocorrelation')
ax[0].set_xlabel('block length $n$ / lag');ax[0].set_ylabel('bits per sample / correlation');ax[0].set_ylim(-.1,1.1);ax[0].legend(fontsize=7.5,loc='center right',bbox_to_anchor=(1,.38))
ax[1].plot(rho,dfc,'k-');ax[1].set_xlabel('lag-one correlation $\\rho$');ax[1].set_ylabel('entropy saved (bit per sample)')
fig.tight_layout();fs.save(fig,'ch02_more4_whitenoise',params=dict(seed=1))
