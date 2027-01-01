"""DP-SGD for logistic regression (n=300, d=20): test accuracy against epsilon (RDP accountant, integer orders)."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.special import expit, gammaln, logsumexp
def eps_rdp(q,sig,T,delta=1e-5):
    best=1e9
    for a in range(2,257):
        k=np.arange(a+1); lg=gammaln(a+1)-gammaln(k+1)-gammaln(a-k+1)+(a-k)*np.log1p(-q)+k*np.log(q)+(k*k-k)/(2*sig**2)
        best=min(best,T*logsumexp(lg)/(a-1)+np.log(1/delta)/(a-1))
    return best
rng=np.random.default_rng(2); d=20;N=300; w=rng.normal(size=d)
def data(n): X=rng.normal(size=(n,d)); y=(rng.random(n)<expit(X@w*0.8)).astype(int); return X,y
X,y=data(N);Xt,yt=data(20000); q=0.1;T=150
def dpsgd(sig,C=1.0,lr=0.5,seed=0):
    r=np.random.default_rng(seed); th=np.zeros(d)
    for t in range(T):
        m=r.random(N)<q; g=(expit(X[m]@th)-y[m])[:,None]*X[m]; g=g/np.maximum(1,np.linalg.norm(g,axis=1,keepdims=True)/C)
        th-=lr*(g.sum(0)+sig*C*r.normal(size=d))/(q*N)
    return th
acc=lambda th:((Xt@th>0)==yt).mean(); th=np.zeros(d)
for _ in range(3000): th-=0.5*X.T@(expit(X@th)-y)/N
base=acc(th); sigs=[0.5,0.7,1.0,1.5,2.0,3.0,4.0,6.0]; E=[eps_rdp(q,s,T) for s in sigs]
A=[np.mean([acc(dpsgd(s,seed=k)) for k in range(20)]) for s in sigs]; S=[np.std([acc(dpsgd(s,seed=k)) for k in range(20)]) for s in sigs]
fig,ax=plt.subplots(); ax.errorbar(E,A,yerr=S,fmt='k-o',ms=3,capsize=2,label='DP-SGD'); ax.axhline(base,color='r',ls='--',label='non-private'); ax.set_xscale('log')
ax.set_xlabel('privacy budget $\\varepsilon$ ($\\delta=10^{-5}$, 150 steps)'); ax.set_ylabel('test accuracy'); ax.legend(loc='lower right')
fs.save(fig,'ch33_ml_dpsgd',params=dict(N=N,d=d,q=q,T=T,clip=1.0))
for s,e,a in zip(sigs,E,A): print(s,round(e,2),round(a,3))
print('base',base)
