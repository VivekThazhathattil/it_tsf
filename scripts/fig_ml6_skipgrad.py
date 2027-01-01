import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(2)
def gn(L,n,skip,gain,alpha):
    Ws=[rng.normal(size=(n,n))*gain/np.sqrt(n) for _ in range(L)];h=rng.normal(size=n);Js=[]
    for W in Ws:
        a=np.tanh(W@h);J=(1-a**2)[:,None]*W
        if skip: J=np.eye(n)+alpha*J;h=h+alpha*a
        else: h=a
        Js.append(J)
    g=rng.normal(size=n);g/=np.linalg.norm(g);o=[]
    for J in reversed(Js): g=J.T@g;o.append(np.linalg.norm(g))
    return o[::-1]
L=50;fig,ax=plt.subplots();l=np.arange(1,L+1)
for i,(g,a,sk,lab) in enumerate([(0.8,1,0,'plain, gain 0.8'),(1.5,1,0,'plain, gain 1.5'),(1.0,1,1,r'residual, $\alpha=1$'),(1.0,1/np.sqrt(L),1,r'residual, $\alpha=1/\sqrt{L}$')]):
    r=np.mean([gn(L,64,sk,g,a) for _ in range(20)],axis=0);ax.semilogy(l,np.maximum(r,1e-12),color='krbc'[i],ls=fs.LS[i],label=lab)
ax.set_xlabel('layer $\\ell$');ax.set_ylabel(r'gradient norm');ax.legend()
fs.save(fig,'ch34_ml_skipgrad',params=dict(L=L,width=64,reps=20,seed=2))
