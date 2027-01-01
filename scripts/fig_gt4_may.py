"""May's stability criterion: eigenvalues of M=-I+random (S species, connectance C, strength sigma)."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
rng=np.random.default_rng(2)
def mat(S,C,sig):
    M=np.zeros((S,S)); mk=rng.random((S,S))<C; M[mk]=rng.normal(0,sig,mk.sum()); np.fill_diagonal(M,-1); return M
fig,ax=plt.subplots(1,2,figsize=(7.4,3.3))
S,C=200,0.1; th=np.linspace(0,2*np.pi,300)
for sig,c,mk in [(0.1,'k','o'),(0.2,'r','s'),(0.3,'b','^')]:
    ev=np.linalg.eigvals(mat(S,C,sig)); ax[0].plot(ev.real,ev.imag,mk,ms=2.5,color=c)
    R=sig*np.sqrt(S*C); ax[0].plot(-1+R*np.cos(th),R*np.sin(th),color=c,lw=0.8)
ax[0].axvline(0,color='k',ls=':'); ax[0].set_aspect('equal'); ax[0].set_xlabel(r'Re $\lambda$'); ax[0].set_ylabel(r'Im $\lambda$')
for S,C,c,mk,ls in [(50,0.2,'k','o','-'),(100,0.2,'r','s','--'),(200,0.2,'b','^','-.')]:
    x=np.linspace(0.5,1.6,12); p=[]
    for q in x:
        sig=q/np.sqrt(S*C); p.append(np.mean([np.linalg.eigvals(mat(S,C,sig)).real.max()<0 for _ in range(60)]))
    ax[1].plot(x,p,mk+ls,color=c,ms=3,label='$S=%d$'%S)
ax[1].axvline(1,color='k',ls=':'); ax[1].set_xlabel(r'$\sigma\sqrt{SC}$'); ax[1].set_ylabel('fraction of stable communities'); ax[1].legend(fontsize=8)
fs.save(fig,'ch36_gt_may',params=dict(C=0.1))
